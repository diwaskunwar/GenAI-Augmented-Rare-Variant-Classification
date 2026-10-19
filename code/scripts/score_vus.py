"""Deploy the classifiers on real unlabelled variants and ask what changes.

Every number in the main results rests on held-out variants that already carry a label.
The clinical use for this machinery is the opposite case: a variant of uncertain
significance, where no label exists and none is coming soon. ClinVar holds 626,880 of
them in the benchmark's proteins.

Without ground truth, accuracy cannot be measured here. Three things can:

1. **Does augmentation move the ranking at all?** Per-protein Spearman correlation
   between the baseline model's ordering of a gene's VUS and the augmented model's. A
   correlation near 1 means augmentation is cosmetic in deployment, whatever the AUROC
   tables say.
2. **Does it change the calls?** Count the VUS that cross the decision threshold, and in
   which direction. A method with no demonstrable accuracy benefit that still reclassifies
   a large share of uncertain variants is a liability, not a neutral change -- so this is
   reported whether or not the correlation looks reassuring.
3. **Does it pull toward or away from the untrained prior?** At ESM2-150M the untrained
   zero-shot score outperformed the supervised classifier on labelled data. If
   augmentation moves the supervised ranking *toward* zero-shot, that is evidence it is
   recovering the prior rather than adding information; if it moves away, it is adding
   something, and the accuracy tables say that something does not help.

Correlations are computed **within protein** and then summarised across proteins. Pooling
VUS from different genes into one Spearman would measure mostly how the between-gene
score offsets happen to line up, which is not a property anyone deploys.

Outputs (results/tables/):
    vus_deployment.csv    -- one row per arm: agreement, flips, zero-shot affinity
    vus_deployment.md     -- the same, readable, with the interpretation
    vus_gene_shift.csv    -- per gene, how much each arm moved the ranking
    vus_scores.parquet    -- per-variant scores under every arm, for clinical follow-up
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    concat_features,
    load,
    pathogenicity_score,
    per_protein_scores_detailed,
)

TABLES = ROOT / "results" / "tables"
TOP_FRACTION = 0.2  # "the variants this model would put forward first"


def within_protein_spearman(protein_id: np.ndarray, a: np.ndarray, b: np.ndarray,
                            min_n: int = 4) -> pd.Series:
    """Spearman rho between two score vectors, computed separately per protein.

    Proteins with fewer than `min_n` VUS are excluded: a rank correlation over three
    points takes only a handful of values and its distribution is not comparable to one
    over twenty.
    """
    out = {}
    for pid in np.unique(protein_id):
        m = protein_id == pid
        if m.sum() < min_n:
            continue
        x, y = a[m], b[m]
        if np.ptp(x) == 0 or np.ptp(y) == 0:
            continue
        rho = spearmanr(x, y).statistic
        if not np.isnan(rho):
            out[pid] = float(rho)
    return pd.Series(out, dtype=float)


def top_set_overlap(protein_id: np.ndarray, a: np.ndarray, b: np.ndarray,
                    fraction: float = TOP_FRACTION) -> pd.Series:
    """Jaccard overlap of each protein's top-ranked VUS under the two score vectors."""
    out = {}
    for pid in np.unique(protein_id):
        idx = np.flatnonzero(protein_id == pid)
        k = max(1, round(len(idx) * fraction))
        if len(idx) < 3:
            continue
        sa = set(idx[np.argsort(-a[idx])[:k]])
        sb = set(idx[np.argsort(-b[idx])[:k]])
        out[pid] = len(sa & sb) / len(sa | sb)
    return pd.Series(out, dtype=float)


def describe(series: pd.Series) -> str:
    if series.empty:
        return "n/a"
    return (f"{series.median():.3f} (IQR {series.quantile(0.25):.3f}-"
            f"{series.quantile(0.75):.3f}, n={len(series)})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True,
                    help="real training features (npz)")
    ap.add_argument("--vus", type=Path, required=True,
                    help="VUS features (npz) from models/esm_features.py")
    ap.add_argument("--vus-table", type=Path,
                    default=ROOT / "data" / "processed" / "vus_input.parquet",
                    help="the parquet the features were built from, for gene and star columns")
    ap.add_argument("--arms", nargs="+", default=[],
                    help="name=path_to_synthetic_features")
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threshold", type=float, default=0.5,
                    help="decision threshold for counting call flips")
    ap.add_argument("--tag", default="vus")
    args = ap.parse_args()

    train, vus = load(args.train), load(args.vus)
    meta_columns = ["protein_id", "mutant", "gene", "stars", "tier"]
    # VariationID is what a reviewer types into ClinVar to pull the record up, so it is
    # carried through to the per-variant output even though nothing here computes on it.
    available = set(pd.read_parquet(args.vus_table).columns)
    if "VariationID" in available:
        meta_columns.append("VariationID")
    meta = pd.read_parquet(args.vus_table, columns=meta_columns)

    # The feature extractor drops long sequences and tier-filtered rows, so the npz is a
    # subset of the parquet in an order set by the extractor. Align on the key rather
    # than assuming the two files still correspond row for row.
    key = pd.DataFrame({"protein_id": vus["protein_id"], "mutant": vus["mutant"]})
    meta = key.merge(meta.drop_duplicates(["protein_id", "mutant"]),
                     on=["protein_id", "mutant"], how="left")
    if meta["gene"].isna().any():
        raise SystemExit(
            f"{int(meta['gene'].isna().sum())} scored VUS are absent from {args.vus_table}; "
            "the features and the table describe different runs")

    zs = pathogenicity_score(vus)

    arms: list[tuple[str, dict | None]] = [("baseline", None)]
    for spec in args.arms:
        name, _, path = spec.partition("=")
        if not path:
            raise SystemExit(f"--arms entries must be name=path, got {spec!r}")
        arms.append((name, load(Path(path))))

    scores: dict[str, np.ndarray] = {}
    fallback: dict[str, int] = {}
    for name, synthetic in arms:
        tr = train if synthetic is None else concat_features([train, synthetic])
        s, fitted = per_protein_scores_detailed(tr, vus, args.kind, args.seed)
        scores[name] = s
        fallback[name] = int((~fitted).sum())
        print(f"  {name}: scored {len(s):,} VUS "
              f"({fallback[name]:,} by the untrained fallback)", flush=True)

    pid = vus["protein_id"]
    rows, gene_rows = [], []
    for name, _ in arms:
        s = scores[name]
        zs_affinity = within_protein_spearman(pid, s, zs)
        row = {
            "arm": name,
            "n_vus": len(s),
            "n_proteins": len(np.unique(pid)),
            "untrained_fallback": fallback[name],
            "zero_shot_affinity": zs_affinity.median() if len(zs_affinity) else np.nan,
            "called_pathogenic": float(np.mean(s > args.threshold)),
        }
        if name != "baseline":
            b = scores["baseline"]
            agree = within_protein_spearman(pid, b, s)
            overlap = top_set_overlap(pid, b, s)
            flips_up = int(np.sum((b <= args.threshold) & (s > args.threshold)))
            flips_down = int(np.sum((b > args.threshold) & (s <= args.threshold)))
            row.update({
                "rank_agreement": agree.median() if len(agree) else np.nan,
                "rank_agreement_q25": agree.quantile(0.25) if len(agree) else np.nan,
                # Most genes are capped at twenty VUS, so the top fifth is four
                # variants and the Jaccard of two four-sets can only take the values
                # 0, 1/7, 1/3, 3/5 and 1. The median therefore lands on 0.6 for every
                # arm and conceals real differences between them; the mean is reported
                # alongside it and is the number worth reading.
                "top_set_overlap": overlap.median() if len(overlap) else np.nan,
                "top_set_overlap_mean": overlap.mean() if len(overlap) else np.nan,
                "flips_to_pathogenic": flips_up,
                "flips_to_benign": flips_down,
                "flip_rate": (flips_up + flips_down) / len(s),
            })
            g = pd.DataFrame({"protein_id": agree.index, "rank_agreement": agree.values})
            g["arm"] = name
            gene_rows.append(g.merge(meta.drop_duplicates("protein_id")[
                ["protein_id", "gene", "tier"]], on="protein_id", how="left"))
        rows.append(row)

    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"{args.tag}_deployment.csv", index=False)

    per_variant = meta.copy()
    for name in scores:
        per_variant[f"score_{name}"] = scores[name]
    per_variant["zero_shot_pathogenicity"] = zs
    per_variant.to_parquet(TABLES / f"{args.tag}_scores.parquet", index=False)

    shift = (pd.concat(gene_rows, ignore_index=True).sort_values("rank_agreement")
             if gene_rows else pd.DataFrame())
    if len(shift):
        shift.to_csv(TABLES / f"{args.tag}_gene_shift.csv", index=False)

    # The individual variants augmentation moves most. A gene-level table says where to
    # look; this says what to look at, in a form someone can paste into ClinVar. It is the
    # output a clinical reviewer can actually act on, which the aggregate numbers are not.
    movers = pd.DataFrame()
    if len(arms) > 1:
        rows_moved = []
        for name, _ in arms[1:]:
            delta = scores[name] - scores["baseline"]
            frame = per_variant.copy()
            frame["arm"] = name
            frame["score_change"] = delta
            frame["direction"] = np.where(delta > 0, "toward pathogenic", "toward benign")
            rows_moved.append(frame.reindex(
                delta.__abs__().argsort()[::-1][:200]))
        movers = pd.concat(rows_moved, ignore_index=True)
        keep = [c for c in ["arm", "gene", "protein_id", "mutant", "VariationID", "stars",
                            "tier", "score_baseline", "zero_shot_pathogenicity",
                            "score_change", "direction"] if c in movers.columns]
        movers[keep].to_csv(TABLES / f"{args.tag}_top_movers.csv", index=False)

    # --- report ---------------------------------------------------------------------
    n = len(zs)
    lines = [
        "# Deploying the classifiers on real variants of uncertain significance",
        "",
        f"**{n:,}** ClinVar VUS across **{len(np.unique(pid)):,}** proteins, scored by a "
        "per-gene classifier. These variants carry no label, so nothing here is an "
        "accuracy measurement. What can be measured is whether augmentation changes the "
        "output a laboratory would receive.",
        "",
        table.to_markdown(index=False, floatfmt=".4f"),
        "",
    ]

    if len(arms) > 1:
        lines += ["## Does augmentation change the ranking?", ""]
        for name, _ in arms[1:]:
            agree = within_protein_spearman(pid, scores["baseline"], scores[name])
            overlap = top_set_overlap(pid, scores["baseline"], scores[name])
            r = table.set_index("arm").loc[name]
            lines += [
                f"- **`{name}`** — within-gene rank agreement with baseline "
                f"{describe(agree)}; overlap of each gene's top "
                f"{TOP_FRACTION:.0%} mean {overlap.mean():.3f}, {describe(overlap)}. "
                f"{int(r.flips_to_pathogenic):,} VUS cross the threshold toward "
                f"pathogenic and {int(r.flips_to_benign):,} toward benign "
                f"({r.flip_rate:.1%} of the set).",
            ]
        lines += [
            "",
            "A rank agreement well below 1 with no accuracy benefit in the held-out "
            "results is the uncomfortable combination: the augmented model reorders real "
            "clinical variants without evidence that the new order is better.",
            "",
        ]

    lines += [
        "## Affinity with the untrained model",
        "",
        "`zero_shot_affinity` is the median within-gene Spearman correlation between an "
        "arm's scores and the untrained ESM2 zero-shot score. It says how much of each "
        "model's ordering is inherited from the language model rather than learned from "
        "the labels.",
        "",
    ]
    base_aff = table.set_index("arm").loc["baseline", "zero_shot_affinity"]
    for name, _ in arms[1:]:
        aff = table.set_index("arm").loc[name, "zero_shot_affinity"]
        direction = "toward" if aff > base_aff else "away from"
        lines.append(
            f"- `{name}`: {aff:.3f} against the baseline's {base_aff:.3f} — "
            f"augmentation moves the ranking {direction} the untrained prior.")
    lines.append("")

    if len(shift):
        lines += [
            "## Genes whose ranking moves most",
            "",
            "Low agreement means augmentation rewrites that gene's VUS ordering. These "
            "are where a clinical reviewer should look first.",
            "",
            shift.head(12)[["arm", "gene", "tier", "rank_agreement"]]
                 .to_markdown(index=False, floatfmt=".3f"),
            "",
        ]

    if "stars" in meta:
        by_star = (per_variant.groupby("stars")
                   .agg(n=("mutant", "size"),
                        zero_shot=("zero_shot_pathogenicity", "mean")))
        for name in scores:
            by_star[name] = per_variant.groupby("stars")[f"score_{name}"].mean()
        lines += [
            "## By ClinVar review status",
            "",
            by_star.round(4).to_markdown(),
            "",
            "Review status runs 0 (no assertion criteria) to 4 (practice guideline). A "
            "VUS reviewed by an expert panel is uncertain on purpose rather than for want "
            "of attention, so a model that scores those the same way it scores "
            "thinly-reviewed variants is not distinguishing the two situations.",
            "",
        ]

    if len(movers):
        cols = [c for c in ["arm", "gene", "mutant", "VariationID", "stars",
                            "score_change", "direction"] if c in movers.columns]
        lines += [
            "## The variants that move most",
            "",
            "Individual variants whose score changes most between the baseline and an "
            "augmented arm. This is the table a clinical reviewer can act on: a gene-level "
            "figure says where to look, and this says what to look at. The full list of "
            f"200 per arm is in `{args.tag}_top_movers.csv`.",
            "",
            movers.head(15)[cols].to_markdown(index=False, floatfmt=".4f"),
            "",
        ]

    lines += [
        "## Caveats",
        "",
        f"- The decision threshold is {args.threshold}, which is arbitrary: these are "
        "class-weighted logistic regressions and no clinical operating point has been "
        "calibrated. Flip *counts* therefore indicate magnitude of change, not "
        "misclassification.",
        "- Proteins longer than the ESM2 context limit are excluded, which is a large "
        "share of the pool. See `data/processed/vus_input.json` for the attrition.",
        "- No ground truth exists for these variants. Nothing here should be read as an "
        "accuracy result.",
        "",
    ]

    (TABLES / f"{args.tag}_deployment.md").write_text("\n".join(lines) + "\n")
    print()
    print(table.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print(f"\nwrote -> {TABLES}/{args.tag}_deployment.{{csv,md}}")
    print(f"         {TABLES}/{args.tag}_scores.parquet")


if __name__ == "__main__":
    main()
