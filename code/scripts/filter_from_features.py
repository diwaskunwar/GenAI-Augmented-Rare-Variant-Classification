"""Rebuild an arm's filtered variant list from its feature file alone.

The two filters the study runs, ``blosum`` and ``score_floor``, need only the
substitution and the ESM2 score of each proposal, and the feature file carries both.
So when an arm's ``synthetic_<arm>_filtered.parquet`` was not kept, it can be rebuilt
without regenerating anything, and fed to ``subset_features.py`` as usual.

This is checked rather than assumed: on every arm whose filtered parquet survived
(threshold and neighbour at 5x, threshold at 20x, a 1x neighbour replicate) the rebuild
matches the original variant for variant. Pass ``--check`` with such a parquet to repeat
that comparison; the script refuses to write if it fails.

Usage
-----
    uv run python scripts/filter_from_features.py \\
        --features data/kaggle_extras/features_syn_neighbour_1x.npz \\
        --real-features data/kaggle_extras/features_train.npz \\
        --out data/kaggle_extras/synthetic_neighbour_1x_filtered.parquet
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from generation.filters import blosum_filter, score_floor_filter  # noqa: E402


def rebuild(syn: dict, real: dict) -> pd.DataFrame:
    """The proposals that pass ``blosum`` and ``score_floor``, as the filter step keeps them."""
    table = pd.DataFrame({"protein_id": syn["protein_id"], "mutant": syn["mutant"],
                          "esm_score": syn["zero_shot"], "label": syn["label"]})
    real_scores = pd.DataFrame({"protein_id": real["protein_id"],
                                "esm_score": real["zero_shot"]})
    keep = blosum_filter(table) & score_floor_filter(table, real_scores)
    return table[keep].reset_index(drop=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", type=Path, required=True)
    ap.add_argument("--real-features", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--check", type=Path,
                    help="an original filtered parquet the rebuild must reproduce exactly")
    args = ap.parse_args()

    with np.load(args.features, allow_pickle=True) as z:
        syn = {k: z[k] for k in ("protein_id", "mutant", "zero_shot", "label")}
    with np.load(args.real_features, allow_pickle=True) as z:
        real = {k: z[k] for k in ("protein_id", "zero_shot")}
    kept = rebuild(syn, real)

    if args.check:
        ref = pd.read_parquet(args.check, columns=["protein_id", "mutant"])
        mine = set(zip(kept["protein_id"], kept["mutant"]))
        theirs = set(zip(ref["protein_id"], ref["mutant"]))
        if mine != theirs:
            raise SystemExit(f"rebuild differs from {args.check.name} in "
                             f"{len(mine ^ theirs)} variants; not writing")
        print(f"matches {args.check.name} exactly ({len(mine):,} variants)")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    kept.to_parquet(args.out, index=False)
    print(f"kept {len(kept):,}/{len(syn['mutant']):,} -> {args.out}")


if __name__ == "__main__":
    main()
