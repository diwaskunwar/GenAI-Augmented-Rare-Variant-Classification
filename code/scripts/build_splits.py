"""Build per-protein train/val/test splits for the clinical (VUS-like) benchmark.

Design notes
------------
ProteinGym's clinical substitution set is already the data-scarce regime this
project targets: 2,525 proteins, median 12 labelled variants per protein, and
every protein carries both Pathogenic and Benign examples.

Splits are made *within* each protein (not across proteins) because the research
question is "does augmentation rescue a sparse gene?" -- the classifier must be
evaluated on held-out variants of the same gene it was trained on, which is how
a clinical lab would actually use it.

Proteins are bucketed into sparsity tiers so results can be reported as a
function of label scarcity (the expected place where augmentation helps most).

Outputs (data/processed/):
    variants_train.parquet / variants_val.parquet / variants_test.parquet
    protein_manifest.csv   -- one row per protein: counts, tier, split sizes
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "proteingym" / "clinical_substitutions.parquet"
OUT = ROOT / "data" / "processed"

LABEL_MAP = {"Pathogenic": 1, "Benign": 0}

# (tier name, inclusive upper bound on labelled variants per protein)
TIERS = [("ultra_sparse", 10), ("sparse", 30), ("moderate", 100), ("rich", np.inf)]


def tier_of(n: int) -> str:
    for name, upper in TIERS:
        if n <= upper:
            return name
    return TIERS[-1][0]


def split_protein(df: pd.DataFrame, val_frac: float, test_frac: float, rng: np.random.Generator):
    """Stratified within-protein split. Guarantees >=1 test example per class
    when the protein has >=2 examples of that class."""
    parts = {"train": [], "val": [], "test": []}
    for _label, grp in df.groupby("label"):
        idx = rng.permutation(grp.index.to_numpy())
        n = len(idx)
        n_test = max(1, round(n * test_frac)) if n >= 2 else 0
        n_val = max(1, round(n * val_frac)) if n - n_test >= 2 else 0
        parts["test"].append(idx[:n_test])
        parts["val"].append(idx[n_test : n_test + n_val])
        parts["train"].append(idx[n_test + n_val :])
    return {k: np.concatenate(v) if v else np.array([], dtype=int) for k, v in parts.items()}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--val-frac", type=float, default=0.15)
    ap.add_argument("--test-frac", type=float, default=0.20)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--min-variants", type=int, default=4,
                    help="drop proteins with fewer labelled variants than this")
    args = ap.parse_args()

    df = pd.read_parquet(RAW)
    df["label"] = df["annotation"].map(LABEL_MAP)
    unmapped = df["label"].isna().sum()
    if unmapped:
        raise ValueError(f"{unmapped} rows have an annotation outside {sorted(LABEL_MAP)}")
    df["label"] = df["label"].astype(int)

    counts = df.groupby("protein_id").size()
    keep = counts[counts >= args.min_variants].index
    dropped = len(counts) - len(keep)
    df = df[df["protein_id"].isin(keep)].reset_index(drop=True)

    rng = np.random.default_rng(args.seed)
    df["split"] = pd.NA
    for _pid, grp in df.groupby("protein_id"):
        for split_name, idx in split_protein(grp, args.val_frac, args.test_frac, rng).items():
            df.loc[idx, "split"] = split_name

    df["n_protein_variants"] = df.groupby("protein_id")["mutant"].transform("size")
    df["tier"] = df["n_protein_variants"].map(tier_of)

    OUT.mkdir(parents=True, exist_ok=True)
    for split_name in ("train", "val", "test"):
        sub = df[df["split"] == split_name].drop(columns=["split"])
        sub.to_parquet(OUT / f"variants_{split_name}.parquet", index=False)

    manifest = (
        df.pivot_table(index=["protein_id", "tier", "n_protein_variants"],
                       columns="split", values="mutant", aggfunc="size")
        .fillna(0).astype(int).reset_index()
    )
    pos = df.groupby("protein_id")["label"].mean().rename("frac_pathogenic")
    manifest = manifest.merge(pos, on="protein_id")
    manifest.to_csv(OUT / "protein_manifest.csv", index=False)

    print(f"proteins kept {len(keep)}  dropped(<{args.min_variants} variants) {dropped}")
    print(f"variants total {len(df)}")
    print(df.groupby(["tier", "split"]).size().unstack(fill_value=0).to_string())
    print(f"\nwrote -> {OUT}")


if __name__ == "__main__":
    main()
