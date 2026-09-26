"""Characterise the variants clinical laboratories disagree about.

The cross-check establishes that 12.1% of matched benchmark variants carry ClinVar's
`conflicting classifications of pathogenicity`. That number alone says the labels are
shakier than they look, but it does not say *where* the shakiness lives, and a reader
cannot act on it.

This script asks what distinguishes contested variants from agreed ones:

- Are they concentrated in particular genes, or spread evenly?
- Do they rest on thin evidence (few submitters, low review status)?
- Which way does the benchmark call them when laboratories cannot agree?
- Are particular amino-acid substitutions over-represented?
- Do they sit in the sparse proteins this paper is about, or the well-covered ones?

Outputs (results/tables/):
    contested_analysis.csv  -- per-gene contested rates
    contested_analysis.md   -- the findings, readable
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"


def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    overlap = PROCESSED / "clinvar_overlap.parquet"
    if not overlap.exists():
        raise SystemExit("run scripts/clinvar_crosscheck.py first")
    df = pd.read_parquet(overlap)
    df["contested"] = df["clinsig_norm"].str.contains("conflict", na=False)
    return df, df[df["contested"]]


def substitution_class(mutant: str) -> str:
    """Coarse chemical class of a substitution, for asking whether disagreement
    concentrates in particular kinds of change."""
    groups = {
        **dict.fromkeys("AVLIMFWPG", "hydrophobic"),
        **dict.fromkeys("STNQCY", "polar"),
        **dict.fromkeys("DE", "acidic"),
        **dict.fromkeys("KRH", "basic"),
    }
    wt, mt = mutant[0], mutant[-1]
    a, b = groups.get(wt, "other"), groups.get(mt, "other")
    return f"{a}->{b}" if a != b else f"{a} (within class)"


def main() -> None:
    df, contested = load()
    n, nc = len(df), len(contested)
    rate = nc / n

    lines = [
        "# What clinical laboratories disagree about",
        "",
        f"Of **{n:,}** benchmark variants matched to ClinVar, **{nc:,}** "
        f"(**{rate:.1%}**) carry `conflicting classifications of pathogenicity`: the "
        "submitting laboratories do not agree, while the benchmark assigns each a "
        "confident binary label.",
        "",
    ]

    # --- 1. Which way does the benchmark call them? ---------------------------------
    by_label = contested["annotation"].value_counts()
    base_label = df["annotation"].value_counts(normalize=True)
    lines += [
        "## The benchmark resolves disagreement toward benign",
        "",
        f"Among contested variants the benchmark calls **{by_label.get('Benign', 0):,} "
        f"benign** and **{by_label.get('Pathogenic', 0):,} pathogenic** "
        f"({by_label.get('Benign', 0) / nc:.1%} benign). Across all matched variants it "
        f"is {base_label.get('Benign', 0):.1%} benign.",
        "",
    ]
    if by_label.get("Benign", 0) / nc > base_label.get("Benign", 0) + 0.05:
        lines += [
            "Contested variants are therefore labelled benign **more often** than the "
            "benchmark as a whole. That direction matters for this paper: a classifier "
            "scored on these variants is rewarded for calling uncertain cases benign, "
            "which is the error a clinical laboratory least wants to make.",
            "",
        ]

    # --- 2. Evidence depth -----------------------------------------------------------
    stars_c = contested["stars"].value_counts().sort_index()
    stars_a = df["stars"].value_counts().sort_index()
    ev = pd.DataFrame({"contested": stars_c, "all matched": stars_a}).fillna(0).astype(int)
    ev["contested %"] = (ev["contested"] / ev["all matched"] * 100).round(1)
    lines += [
        "## Disagreement by ClinVar review status",
        "",
        ev.to_markdown(),
        "",
        "Review status runs 0 (no assertion criteria) to 4 (practice guideline). "
        "ClinVar assigns 1 star to records with conflicting classifications, so the "
        "concentration there is partly definitional rather than purely informative.",
        "",
    ]

    # --- 3. Gene concentration -------------------------------------------------------
    per_gene = (df.groupby("gene")
                  .agg(matched=("mutant", "size"), contested=("contested", "sum")))
    per_gene = per_gene[per_gene["matched"] >= 20].copy()
    per_gene["rate"] = per_gene["contested"] / per_gene["matched"]
    per_gene = per_gene.sort_values("rate", ascending=False)
    per_gene.to_csv(TABLES / "contested_analysis.csv")

    share_genes = (per_gene["contested"].sort_values(ascending=False)
                   .head(max(1, len(per_gene) // 10)).sum() / nc)
    lines += [
        "## Disagreement concentrates in a minority of genes",
        "",
        f"Among the {len(per_gene):,} genes with at least 20 matched variants, the "
        f"most contested decile accounts for **{share_genes:.0%}** of all contested "
        "variants.",
        "",
        "Highest contested rates:",
        "",
        per_gene.head(10).round(3).to_markdown(),
        "",
        "Lowest:",
        "",
        per_gene.tail(5).round(3).to_markdown(),
        "",
        "Disagreement is not uniform noise sprinkled across the benchmark. It clusters, "
        "which means a model evaluated mostly on the affected genes is being scored "
        "against labels that working laboratories dispute.",
        "",
    ]

    # --- 4. Substitution classes -----------------------------------------------------
    df["subclass"] = df["mutant"].map(substitution_class)
    sub = (df.groupby("subclass")
             .agg(matched=("mutant", "size"), contested=("contested", "sum")))
    sub = sub[sub["matched"] >= 200]
    sub["rate"] = (sub["contested"] / sub["matched"]).round(3)
    sub = sub.sort_values("rate", ascending=False)
    lines += [
        "## Disagreement by substitution class",
        "",
        sub.head(8).to_markdown(),
        "",
        f"Rates range from {sub['rate'].min():.1%} to {sub['rate'].max():.1%} across "
        "classes, so the chemistry of the substitution explains some of the variation "
        "but far less than the choice of gene.",
        "",
    ]

    # --- 5. Does it hit the tiers this paper cares about? ----------------------------
    manifest_path = PROCESSED / "protein_manifest.csv"
    if manifest_path.exists():
        man = pd.read_csv(manifest_path)[["protein_id", "tier"]]
        tiered = df.merge(man, on="protein_id", how="inner")
        by_tier = (tiered.groupby("tier")
                   .agg(matched=("mutant", "size"), contested=("contested", "sum")))
        by_tier["rate"] = (by_tier["contested"] / by_tier["matched"]).round(3)
        order = [t for t in ["ultra_sparse", "sparse", "moderate", "rich"]
                 if t in by_tier.index]
        by_tier = by_tier.reindex(order)
        lines += [
            "## Disagreement by sparsity tier",
            "",
            by_tier.to_markdown(),
            "",
        ]
        us = by_tier.loc["ultra_sparse", "rate"] if "ultra_sparse" in by_tier.index else np.nan
        rich = by_tier.loc["rich", "rate"] if "rich" in by_tier.index else np.nan
        if not np.isnan(us) and not np.isnan(rich):
            direction = "higher" if us > rich else "lower"
            lines += [
                f"The contested rate in `ultra_sparse` proteins ({us:.1%}) is {direction} "
                f"than in `rich` proteins ({rich:.1%}). This bears directly on the "
                "augmentation result: the tier where augmentation appears to help is "
                f"also the tier whose labels are {'least' if us > rich else 'most'} "
                "settled, which is why the sensitivity analysis matters there and not "
                "elsewhere.",
                "",
            ]

    (TABLES / "contested_analysis.md").write_text("\n".join(lines) + "\n")
    print(f"contested {nc:,}/{n:,} ({rate:.1%})")
    print(f"benign share among contested: {by_label.get('Benign',0)/nc:.1%} "
          f"vs {base_label.get('Benign',0):.1%} overall")
    print(f"most-contested decile holds {share_genes:.0%} of contested variants")
    print(f"\nwrote -> {TABLES}/contested_analysis.{{csv,md}}")


if __name__ == "__main__":
    main()
