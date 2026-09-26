"""Select the rows of a feature file that survive a filter, without re-running ESM2.

The filtered synthetic set is always a subset of the unfiltered one -- the filters only
ever remove proposals, never alter or add them. Featurising both separately would run
the model twice over the same sequences for no reason, so the filtered feature file is
derived by row selection instead.

That equivalence is worth stating because it is load-bearing: if a filter ever *changed*
a variant rather than dropping it, this script would silently produce wrong features.
It therefore fails loudly if the filtered table contains anything the feature file does
not already hold.

Usage
-----
    uv run python scripts/subset_features.py \\
        --features data/interim/proof/features_syn_neighbour_1x.npz \\
        --keep     data/interim/proof/synthetic_neighbour_1x_filtered.parquet \\
        --out      data/interim/proof/features_syn_neighbour_1x_filtered.npz
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--features", type=Path, required=True,
                    help="npz written by models/esm_features.py for the unfiltered set")
    ap.add_argument("--keep", type=Path, required=True,
                    help="parquet of the variants that survived filtering")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    with np.load(args.features, allow_pickle=True) as z:
        data = {k: z[k] for k in z.files}

    keep = pd.read_parquet(args.keep, columns=["protein_id", "mutant"])
    wanted = set(zip(keep["protein_id"], keep["mutant"]))

    have = list(zip(data["protein_id"], data["mutant"]))
    missing = wanted - set(have)
    if missing:
        raise SystemExit(
            f"{len(missing)} filtered variants are absent from {args.features.name}. "
            "The filter changed variants rather than only dropping them, so features "
            "cannot be reused -- re-run models/esm_features.py on the filtered table."
        )

    mask = np.fromiter((k in wanted for k in have), dtype=bool, count=len(have))
    subset = {k: v[mask] for k, v in data.items()}

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, **subset)
    print(f"kept {mask.sum():,}/{len(mask):,} rows -> {args.out}")


if __name__ == "__main__":
    main()
