"""Plausibility filters for synthetic variants.

This is the methodological core of the project. Generative models produce sequences
that are statistically likely under the model but not necessarily biologically
meaningful, and an unfiltered synthetic set injects label noise straight into training.
Each filter below is a different hypothesis about what "implausible" means, and the
paper's ablation is over which ones actually protect the classifier.

Filters
-------
``blosum``      reject substitutions that BLOSUM62 scores as implausibly exotic.
                Cheap, model-independent, CPU-only -- the honest floor that any
                learned filter has to beat.
``score_floor`` reject proposals whose ESM2 wild-type-marginal score falls outside the
                range spanned by the protein's *real* variants. Keeps generation inside
                the region where the model has been shown to track reality.
``embedding``   reject proposals whose embedding sits further from every real variant
                of that protein than the real variants sit from each other. Catches
                off-manifold samples the scalar filters miss.
``conservation``NOT IMPLEMENTED -- needs per-protein MSAs from ProteinGym, which are a
                large separate download. Left as a stub so the ablation table has a
                named slot for it.

Only ``blosum`` requires no model outputs, so it is the one filter that runs on the
project laptop; the others consume a features file produced on a GPU machine.

Usage
-----
    uv run python generation/filters.py \\
        --synthetic data/interim/synthetic_train.parquet \\
        --real data/processed/variants_train.parquet \\
        --out data/interim/synthetic_train_filtered.parquet \\
        --filters blosum score_floor
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

# BLOSUM62 ships with biopython; no download needed.
from Bio.Align import substitution_matrices


def parse_mutant(mutant: str) -> tuple[str, int, str]:
    return mutant[0], int(mutant[1:-1]), mutant[-1]


def blosum_filter(syn: pd.DataFrame, min_score: int = -3) -> np.ndarray:
    """Keep substitutions whose BLOSUM62 score is at or above `min_score`.

    -3 is deliberately permissive: it removes only the chemically outlandish swaps
    (W->P and friends) rather than everything unusual, because genuinely pathogenic
    variants are often exactly the drastic ones. A stricter cut-off would filter out
    the signal along with the noise.
    """
    blosum = substitution_matrices.load("BLOSUM62")
    scores = np.array([
        blosum[parse_mutant(m)[0], parse_mutant(m)[2]] for m in syn["mutant"]
    ])
    return scores >= min_score


def score_floor_filter(syn: pd.DataFrame, real_scores: pd.DataFrame,
                       margin: float = 0.0) -> np.ndarray:
    """Keep proposals whose ESM2 score lies within the real variants' observed range.

    `real_scores` must have columns protein_id, esm_score. `margin` widens the window
    (in log-odds units) if the real range is too tight to leave room for anything new.
    """
    if "esm_score" not in syn.columns:
        raise ValueError("synthetic table has no esm_score column -- run synthesize.py first")
    bounds = real_scores.groupby("protein_id")["esm_score"].agg(["min", "max"])
    lo = syn["protein_id"].map(bounds["min"]) - margin
    hi = syn["protein_id"].map(bounds["max"]) + margin
    within = (syn["esm_score"] >= lo) & (syn["esm_score"] <= hi)
    # Proteins with no real score available are kept rather than silently dropped.
    return (within | lo.isna()).to_numpy()


def embedding_filter(syn_emb: np.ndarray, syn_protein: np.ndarray,
                     real_emb: np.ndarray, real_protein: np.ndarray,
                     quantile: float = 0.95) -> np.ndarray:
    """Keep proposals within the real variants' own spread, per protein.

    The threshold is the `quantile` of pairwise distances among that protein's real
    variants -- i.e. a proposal is rejected only if it is further out than the real
    variants are from each other.
    """
    keep = np.ones(len(syn_emb), dtype=bool)
    for pid in np.unique(syn_protein):
        r = real_emb[real_protein == pid]
        s_idx = np.flatnonzero(syn_protein == pid)
        if len(r) < 2 or len(s_idx) == 0:
            continue
        real_pairwise = np.linalg.norm(r[:, None, :] - r[None, :, :], axis=-1)
        threshold = np.quantile(real_pairwise[np.triu_indices(len(r), k=1)], quantile)
        nearest = np.linalg.norm(syn_emb[s_idx][:, None, :] - r[None, :, :], axis=-1).min(1)
        keep[s_idx] = nearest <= threshold
    return keep


def conservation_filter(*_args, **_kwargs) -> np.ndarray:
    raise NotImplementedError(
        "The conservation filter needs per-protein MSAs from ProteinGym "
        "(https://proteingym.org, a separate multi-GB download). Fetch the alignments "
        "named in reference_clinical_substitutions.csv:MSA_filename, compute per-position "
        "entropy, and reject substitutions at positions whose conservation is inconsistent "
        "with the proposed label."
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--synthetic", type=Path, required=True)
    ap.add_argument("--real", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--filters", nargs="+", default=["blosum"],
                    choices=["blosum", "score_floor", "embedding"])
    ap.add_argument("--real-features", type=Path,
                    help="npz from models/esm_features.py; required for score_floor "
                         "and embedding")
    ap.add_argument("--synthetic-features", type=Path,
                    help="npz of features for the synthetic variants; required for embedding")
    ap.add_argument("--blosum-min", type=int, default=-3)
    ap.add_argument("--embedding-quantile", type=float, default=0.95)
    args = ap.parse_args()

    syn = pd.read_parquet(args.synthetic)
    keep = np.ones(len(syn), dtype=bool)
    report = []

    for name in args.filters:
        if name == "blosum":
            mask = blosum_filter(syn, args.blosum_min)
        elif name == "score_floor":
            if not args.real_features:
                ap.error("--real-features is required for the score_floor filter")
            with np.load(args.real_features, allow_pickle=True) as z:
                real_scores = pd.DataFrame({
                    "protein_id": z["protein_id"], "esm_score": z["zero_shot"],
                })
            mask = score_floor_filter(syn, real_scores)
        else:  # embedding
            if not (args.real_features and args.synthetic_features):
                ap.error("--real-features and --synthetic-features are required for "
                         "the embedding filter")
            with np.load(args.real_features, allow_pickle=True) as z:
                real_emb, real_protein = z["emb_delta"], z["protein_id"]
            with np.load(args.synthetic_features, allow_pickle=True) as z:
                syn_emb, syn_protein = z["emb_delta"], z["protein_id"]
            mask = embedding_filter(syn_emb, syn_protein, real_emb, real_protein,
                                    args.embedding_quantile)

        report.append((name, int(mask.sum()), len(mask)))
        keep &= mask

    filtered = syn[keep].reset_index(drop=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    filtered.to_parquet(args.out, index=False)

    for name, kept, total in report:
        print(f"{name:14s} kept {kept:,}/{total:,} ({kept / total:.1%})")
    print(f"combined       kept {keep.sum():,}/{len(keep):,} ({keep.mean():.1%})")
    print(f"label balance after filtering: {filtered['label'].mean():.1%} pathogenic")
    print(f"wrote -> {args.out}")


if __name__ == "__main__":
    main()
