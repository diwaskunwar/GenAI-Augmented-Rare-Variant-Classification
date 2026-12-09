"""Put uncertainty on every reported effect.

The first version of this study reported single-seed AUROC differences with no interval
around them, which is not enough to distinguish an effect from noise. This script adds
the three things a reviewer will ask for:

1. **Seed variance.** Each arm is retrained across several seeds. Classifier fitting is
   cheap once the features exist, so there is no excuse for reporting one run.
2. **Bootstrap confidence intervals** on AUROC, resampling *proteins* rather than
   variants. Variants within a protein are not independent -- they share a sequence, a
   wild type and a label distribution -- so resampling variants would understate the
   interval badly.
3. **A paired test across proteins.** For each protein we compute the per-protein AUROC
   under baseline and under the arm, then test the paired differences with a Wilcoxon
   signed-rank test. Pairing by protein is the right unit: it asks whether the arm helps
   *the typical gene*, which is the clinical question, rather than whether it helps the
   pooled variant list, which a few variant-rich genes can dominate.

Outputs (results/tables/):
    significance.csv  -- per arm and tier: mean, seed sd, bootstrap CI, paired p-value
    significance.md   -- the same, readable, with an explicit verdict per row
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    concat_features,
    load,
    per_protein_scores,
    safe_auroc,
)

TABLES = ROOT / "results" / "tables"
TIERS = ["ultra_sparse", "sparse"]


def per_protein_auroc(test: dict, scores: np.ndarray) -> dict[str, float]:
    """AUROC within each protein. Proteins whose test split is single-class are
    undefined and excluded rather than imputed."""
    out = {}
    for pid in np.unique(test["protein_id"]):
        m = test["protein_id"] == pid
        a = safe_auroc(test["label"][m], scores[m])
        if not np.isnan(a):
            out[pid] = a
    return out


def paired_test(arm: np.ndarray, base: np.ndarray) -> tuple[float, int, float]:
    """Mean paired difference, number of genes that changed, and the Wilcoxon p-value.

    The differences are rounded before ranking. Per-gene AUROC lives on a grid of
    1/(n_pos * n_neg), so two genes that moved by the same step should tie. Floating
    point breaks those ties: 0.5 - 0.4 and 0.3 - 0.2 differ in the last bit, and
    averaging identical seed fits moves values by ~1e-16. Broken ties change the ranks
    and so the p-value while leaving the delta untouched, which is how one arm came to
    report two different p-values in two tables. Rounding at 1e-10 sits far below any
    real AUROC step, so it restores the ties without merging distinct values.

    The delta is the mean over every gene passed in, unchanged genes included; the count
    is of changed genes only, since the signed-rank test discards zeros.
    """
    diff = np.round(np.asarray(arm, float) - np.asarray(base, float), 10)
    n_changed = int(np.sum(diff != 0))
    delta = float(np.mean(diff))
    p = float(wilcoxon(diff, zero_method="wilcox").pvalue) if n_changed >= 6 else np.nan
    return delta, n_changed, p


def pratt_p(arm: np.ndarray, base: np.ndarray) -> float:
    """The same signed-rank test with unchanged genes kept in the ranking (Pratt).

    The default discards genes whose AUROC did not move, which in this study is most of
    them. Pratt keeps them when ranking and drops them only from the statistic, so a
    result that holds under both does not depend on how the zeros were treated.
    """
    diff = np.round(np.asarray(arm, float) - np.asarray(base, float), 10)
    if int(np.sum(diff != 0)) < 6:
        return np.nan
    return float(wilcoxon(diff, zero_method="pratt").pvalue)


def bootstrap_ci(test: dict, scores: np.ndarray, mask: np.ndarray,
                 n_boot: int, rng: np.random.Generator) -> tuple[float, float]:
    """Percentile CI for pooled AUROC, resampling proteins with replacement.

    Resampling proteins rather than variants respects the clustering: variants in one
    protein share a sequence and a label distribution, so treating them as independent
    draws would produce an interval that is far too tight.
    """
    proteins = np.unique(test["protein_id"][mask])
    if len(proteins) < 3:
        return (np.nan, np.nan)
    idx_by_protein = {p: np.flatnonzero(mask & (test["protein_id"] == p)) for p in proteins}

    stats = []
    for _ in range(n_boot):
        picked = rng.choice(proteins, size=len(proteins), replace=True)
        idx = np.concatenate([idx_by_protein[p] for p in picked])
        y, s = test["label"][idx], scores[idx]
        if len(np.unique(y)) == 2:
            stats.append(safe_auroc(y, s))
    if len(stats) < 20:
        return (np.nan, np.nan)
    return (float(np.percentile(stats, 2.5)), float(np.percentile(stats, 97.5)))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--arms", nargs="+", default=[],
                    help="name=path_to_synthetic_features")
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--bootstrap", type=int, default=400)
    ap.add_argument("--tag", default="significance",
                    help="output basename, so runs at different model scales do not "
                         "overwrite one another")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    rng = np.random.default_rng(0)

    arms: list[tuple[str, dict | None]] = [("baseline", None)]
    for spec in args.arms:
        name, _, path = spec.partition("=")
        if not path:
            raise SystemExit(f"--arms entries must be name=path, got {spec!r}")
        arms.append((name, load(Path(path))))

    # Score every arm under every seed once; reuse for all downstream statistics.
    scored: dict[str, list[np.ndarray]] = {}
    per_protein: dict[str, list[dict[str, float]]] = {}
    for name, synthetic in arms:
        tr = train if synthetic is None else concat_features([train, synthetic])
        runs, pps = [], []
        for seed in range(args.seeds):
            s = per_protein_scores(tr, test, args.kind, seed)
            runs.append(s)
            pps.append(per_protein_auroc(test, s))
        scored[name] = runs
        per_protein[name] = pps
        print(f"  {name}: {args.seeds} seeds scored", flush=True)

    rows = []
    for name, _ in arms:
        for tier in ["all", *TIERS]:
            mask = (np.ones(len(test["label"]), bool) if tier == "all"
                    else test["tier"] == tier)
            if not mask.any():
                continue
            aurocs = [safe_auroc(test["label"][mask], s[mask]) for s in scored[name]]
            aurocs = [a for a in aurocs if not np.isnan(a)]
            if not aurocs:
                continue
            lo, hi = bootstrap_ci(test, scored[name][0], mask, args.bootstrap, rng)

            delta = p = p_pratt = np.nan
            n_pairs = n_eval = 0
            if name != "baseline":
                # Paired across proteins, averaged over seeds within each protein.
                base = {k: np.mean([d.get(k, np.nan) for d in per_protein["baseline"]])
                        for k in per_protein["baseline"][0]}
                arm = {k: np.mean([d.get(k, np.nan) for d in per_protein[name]])
                       for k in per_protein[name][0]}
                keep = [k for k in base if k in arm
                        and not np.isnan(base[k]) and not np.isnan(arm[k])
                        and (tier == "all" or
                             test["tier"][test["protein_id"] == k][0] == tier)]
                if len(keep) >= 6:
                    b = np.array([base[k] for k in keep])
                    a = np.array([arm[k] for k in keep])
                    delta, n_pairs, p = paired_test(a, b)
                    p_pratt = pratt_p(a, b)
                    n_eval = len(keep)

            rows.append({
                "arm": name, "tier": tier,
                "auroc_mean": float(np.mean(aurocs)),
                "seed_sd": float(np.std(aurocs, ddof=1)) if len(aurocs) > 1 else 0.0,
                "ci_lo": lo, "ci_hi": hi,
                # paired_delta is a mean over every evaluable gene; the test ranks only
                # the genes that changed, so both counts are reported.
                "paired_delta": delta, "n_evaluable": n_eval, "n_changed": n_pairs,
                "p_value": p, "p_pratt": p_pratt,
            })

    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"{args.tag}.csv", index=False)

    lines = [
        "# Effect sizes with uncertainty",
        "",
        f"{args.seeds} seeds per arm; {args.bootstrap} bootstrap resamples over "
        "*proteins* (not variants, which are clustered within proteins); paired "
        "Wilcoxon signed-rank test over per-protein AUROC.",
        "",
        table.to_markdown(index=False, floatfmt=".4f"),
        "",
        "## How to read this",
        "",
        "`seed_sd` is the spread across retraining seeds. If a reported effect is smaller "
        "than roughly twice this, it is not distinguishable from the noise of refitting "
        "the same model.",
        "",
        "`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants "
        "instead would give a far narrower and dishonest interval, because variants "
        "within a protein share a sequence and a label distribution.",
        "",
        "`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged "
        "ones included. `n_changed` counts the proteins whose AUROC moved: the "
        "signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with "
        "the unchanged proteins kept in the ranking.",
        "",
        "`p_value` tests the paired per-protein differences. It asks whether the arm helps "
        "the typical gene, which is the clinical question. A pooled improvement driven by "
        "a handful of variant-rich genes would not show up here, and should not.",
        "",
    ]

    sig = table.dropna(subset=["p_value"])
    if len(sig):
        lines += ["## Verdicts", ""]
        for _, r in sig.iterrows():
            verdict = ("distinguishable from noise" if r.p_value < 0.05
                       else "NOT distinguishable from noise")
            lines.append(
                f"- `{r.arm}` / `{r.tier}`: mean per-protein change "
                f"{r.paired_delta:+.4f} averaged over {int(r.n_evaluable)} evaluable "
                f"proteins, {int(r.n_changed)} of which changed; "
                f"p = {r.p_value:.3g} (Pratt {r.p_pratt:.3g}) --- **{verdict}**.")
        lines.append("")

    (TABLES / f"{args.tag}.md").write_text("\n".join(lines) + "\n")
    print()
    print(table.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print(f"\nwrote -> {TABLES}/{args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
