"""Compare training one classifier per gene against training one across all genes.

The study's headline configuration is a per-gene classifier: a laboratory has a handful of
classified variants in one gene and fits a model on them. Augmentation exists to enlarge
that handful. But the metric tables contain a second configuration that was computed all
along and never examined -- a single classifier fitted across every gene, then applied to
each gene's held-out variants.

If the pooled estimator wins, the conclusion is not "synthesise more variants for this
gene". It is "borrow the variants you already have from other genes", which needs no
generative model and no invented labels. That is a different recommendation entirely, so it
deserves the same test the augmentation arms got: paired, gene by gene, with an interval.

This is *not* the pooling artefact of Section 3.4. That concerns how scores are
*summarised* -- one pooled AUROC over all variants against the mean of per-gene AUROCs on
the same scores. This script concerns how the classifier is *fitted*. Both are evaluated
here by the same per-gene measure, so the comparison is about the estimator alone.

Outputs (results/tables/):
    pooled_vs_pergene.csv  -- per-gene AUROC under both estimators
    pooled_vs_pergene.md   -- the paired test and what it implies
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
    load, pathogenicity_score, per_protein_scores, pooled_scores, safe_auroc,
)

TABLES = ROOT / "results" / "tables"


def per_gene_auroc(test: dict, scores: np.ndarray) -> dict[str, float]:
    out = {}
    for pid in np.unique(test["protein_id"]):
        m = test["protein_id"] == pid
        a = safe_auroc(test["label"][m], scores[m])
        if not np.isnan(a):
            out[pid] = a
    return out


def paired(a: dict[str, float], b: dict[str, float]) -> tuple[float, float, int, int, int]:
    """Mean difference, p-value, and the win/tie/loss counts over shared genes."""
    keys = sorted(set(a) & set(b))
    x = np.array([a[k] for k in keys])
    y = np.array([b[k] for k in keys])
    diff = x - y
    wins = int((diff > 0).sum())
    ties = int((diff == 0).sum())
    losses = int((diff < 0).sum())
    p = float(wilcoxon(x, y, zero_method="wilcox").pvalue) if (diff != 0).sum() >= 6 else np.nan
    return float(diff.mean()), p, wins, ties, losses


def bootstrap_mean_ci(values: np.ndarray, n_boot: int,
                      rng: np.random.Generator) -> tuple[float, float]:
    """Percentile interval on a mean of per-gene differences, resampling genes."""
    if len(values) < 3:
        return (np.nan, np.nan)
    draws = rng.choice(values, size=(n_boot, len(values)), replace=True).mean(axis=1)
    return (float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5)))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--tag", default="pooled_vs_pergene")
    ap.add_argument("--model", default="", help="model name for the report header")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    rng = np.random.default_rng(args.seed)

    estimators = {
        "per-gene": per_protein_scores(train, test, args.kind, args.seed),
        "pooled across genes": pooled_scores(train, test, args.kind, args.seed),
        "zero-shot (untrained)": pathogenicity_score(test),
    }
    per_gene = {name: per_gene_auroc(test, s) for name, s in estimators.items()}

    tier_of = {pid: test["tier"][test["protein_id"] == pid][0]
               for pid in np.unique(test["protein_id"])}

    rows = []
    for pid in sorted(set().union(*per_gene.values())):
        row = {"protein_id": pid, "tier": tier_of[pid],
               "n_test": int((test["protein_id"] == pid).sum())}
        for name, d in per_gene.items():
            row[name] = d.get(pid, np.nan)
        rows.append(row)
    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"{args.tag}.csv", index=False)

    header = f" ({args.model})" if args.model else ""
    lines = [
        f"# One classifier per gene, or one across all of them?{header}",
        "",
        f"{len(table):,} genes with a defined per-gene AUROC; "
        f"{len(test['label']):,} test variants.",
        "",
        "Macro per-gene AUROC:",
        "",
    ]
    macro = {name: float(np.mean(list(d.values()))) for name, d in per_gene.items()}
    lines += [pd.Series(macro, name="macro per-gene AUROC").round(4).to_markdown(), ""]

    comparisons = [
        ("pooled across genes", "per-gene"),
        ("pooled across genes", "zero-shot (untrained)"),
        ("per-gene", "zero-shot (untrained)"),
    ]
    lines += ["## Paired tests over genes", "",
              "| comparison | mean difference | 95% CI | better | tied | worse | p |",
              "|---|---|---|---|---|---|---|"]
    for better, worse in comparisons:
        delta, p, w, t, l = paired(per_gene[better], per_gene[worse])
        keys = sorted(set(per_gene[better]) & set(per_gene[worse]))
        diffs = np.array([per_gene[better][k] - per_gene[worse][k] for k in keys])
        lo, hi = bootstrap_mean_ci(diffs, args.bootstrap, rng)
        pstr = "--" if np.isnan(p) else f"{p:.3g}"
        lines.append(f"| {better} vs {worse} | {delta:+.4f} | "
                     f"{lo:+.4f} to {hi:+.4f} | {w} | {t} | {l} | {pstr} |")
    lines.append("")

    # Per tier, because the whole study is about the sparse end.
    lines += ["## By sparsity tier", ""]
    tier_rows = []
    for tier in ["ultra_sparse", "sparse"]:
        sub = table[table["tier"] == tier]
        if sub.empty:
            continue
        entry = {"tier": tier, "genes": len(sub)}
        for name in per_gene:
            entry[name] = sub[name].mean()
        pids = set(sub["protein_id"])
        delta, p, *_ = paired({k: v for k, v in per_gene["pooled across genes"].items()
                               if k in pids},
                              {k: v for k, v in per_gene["per-gene"].items() if k in pids})
        entry["pooled - per-gene"] = round(delta, 4)
        # Rounding a p-value of 1e-25 to four places prints "0", which reads as a missing
        # value rather than an overwhelming one. Format it as text instead.
        entry["p"] = "--" if np.isnan(p) else f"{p:.2g}"
        tier_rows.append(entry)
    lines += [pd.DataFrame(tier_rows).round(4).to_markdown(index=False), ""]

    best = max(macro, key=macro.get)
    lines += [
        "## What this means",
        "",
        f"The best estimator here is **{best}** ({macro[best]:.4f} macro per-gene AUROC).",
        "",
    ]
    if best == "pooled across genes":
        lines += [
            "That changes the recommendation this paper can make. If a single classifier "
            "fitted across every gene beats one fitted per gene, the answer to having a "
            "dozen labelled variants in a rare-disease gene is not to synthesise more of "
            "them -- it is to use the variants that already exist in other genes. That "
            "requires no generative model and invents no labels, which is precisely the "
            "step this study found to be the failure point.",
            "",
            "The per-gene estimator remains the right description of current laboratory "
            "practice, and it is the configuration augmentation is aimed at. The point is "
            "that the configuration itself, not the amount of data in it, is what limits "
            "accuracy here.",
            "",
        ]

    (TABLES / f"{args.tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:24]))
    print(f"wrote -> {TABLES}/{args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
