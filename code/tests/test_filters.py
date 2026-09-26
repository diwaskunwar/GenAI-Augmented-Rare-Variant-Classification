"""Prove the plausibility filters do what their names claim.

These filters decide which synthetic variants reach the classifier, so a filter that
silently passes everything (or rejects everything) would invalidate the paper's central
comparison while still producing plausible-looking output. Each test below pins the
behaviour to a checkable fact rather than to the filter's own report.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from Bio.Align import substitution_matrices

from generation.filters import (
    blosum_filter,
    conservation_filter,
    embedding_filter,
    score_floor_filter,
)


def synthetic_frame(mutants: list[str], protein: str = "NP_000001.1") -> pd.DataFrame:
    return pd.DataFrame({
        "protein_id": [protein] * len(mutants),
        "mutant": mutants,
        "label": [1] * len(mutants),
    })


# --- blosum ------------------------------------------------------------------------

def test_blosum_keeps_conservative_and_drops_exotic_substitutions():
    """At a strict cut-off, a chemically similar swap survives and a drastic one does not.

    K->R (both basic, BLOSUM62 = +2) versus W->P (aromatic to helix-breaker, = -4).
    """
    blosum = substitution_matrices.load("BLOSUM62")
    assert blosum["K", "R"] > 0 and blosum["W", "P"] < -3, "BLOSUM62 is not as assumed"

    keep = blosum_filter(synthetic_frame(["K10R", "W20P"]), min_score=0)
    assert keep.tolist() == [True, False]


def test_blosum_is_monotone_in_the_cutoff():
    """Raising the threshold can only ever remove more, never fewer."""
    df = synthetic_frame(["K10R", "W20P", "A30G", "D40W", "L50I", "G60W"])
    counts = [blosum_filter(df, min_score=c).sum() for c in (-4, -2, 0, 2)]
    assert counts == sorted(counts, reverse=True), counts
    assert counts[0] > counts[-1], "cut-off had no effect at all"


def test_blosum_default_is_permissive_by_design():
    """-3 is meant to remove only outlandish swaps. Prove it keeps real clinical
    variants: pathogenic variants are often drastic, and filtering them out would
    destroy the signal along with the noise."""
    real = pd.read_parquet(
        __import__("pathlib").Path(__file__).resolve().parents[1]
        / "data" / "processed" / "variants_train.parquet",
        columns=["protein_id", "mutant", "label"],
    ).head(2000)
    keep = blosum_filter(real, min_score=-3)
    assert keep.mean() > 0.95, f"default cut-off rejects {1 - keep.mean():.1%} of real variants"


# --- score floor -------------------------------------------------------------------

def test_score_floor_keeps_only_proposals_inside_the_real_range():
    syn = synthetic_frame(["A1G", "A2G", "A3G"])
    syn["esm_score"] = [-1.0, 0.0, -99.0]  # third is far below anything real
    real = pd.DataFrame({
        "protein_id": ["NP_000001.1"] * 3,
        "esm_score": [-2.0, -1.0, 1.0],
    })
    assert score_floor_filter(syn, real).tolist() == [True, True, False]


def test_score_floor_keeps_proteins_with_no_real_scores_rather_than_dropping_them():
    """Silently discarding a whole protein because it has no reference scores would
    bias the augmented set toward well-covered genes."""
    syn = synthetic_frame(["A1G"], protein="NP_999999.9")
    syn["esm_score"] = [0.0]
    real = pd.DataFrame({"protein_id": ["NP_000001.1"], "esm_score": [0.0]})
    assert score_floor_filter(syn, real).tolist() == [True]


def test_score_floor_requires_the_score_column():
    with pytest.raises(ValueError, match="esm_score"):
        score_floor_filter(synthetic_frame(["A1G"]), pd.DataFrame())


# --- embedding ---------------------------------------------------------------------

def test_embedding_filter_rejects_off_manifold_points():
    """Real variants form a tight cluster; a distant proposal must be rejected and a
    nearby one kept."""
    real_emb = np.array([[0.0, 0.0], [0.1, 0.0], [0.0, 0.1], [0.1, 0.1]])
    real_protein = np.array(["P"] * 4)
    syn_emb = np.array([[0.05, 0.05], [50.0, 50.0]])
    syn_protein = np.array(["P", "P"])

    keep = embedding_filter(syn_emb, syn_protein, real_emb, real_protein, quantile=0.95)
    assert keep.tolist() == [True, False]


def test_embedding_filter_passes_proteins_with_too_few_real_variants():
    """With one real variant there is no spread to compare against; the filter must
    abstain rather than invent a threshold."""
    keep = embedding_filter(
        np.array([[9.0, 9.0]]), np.array(["P"]),
        np.array([[0.0, 0.0]]), np.array(["P"]),
    )
    assert keep.tolist() == [True]


def test_embedding_filter_is_per_protein():
    """A proposal must be judged against its own protein's variants, not another's."""
    real_emb = np.array([[0.0, 0.0], [0.1, 0.1], [10.0, 10.0], [10.1, 10.1]])
    real_protein = np.array(["A", "A", "B", "B"])
    syn_emb = np.array([[0.05, 0.05], [0.05, 0.05]])
    syn_protein = np.array(["A", "B"])

    keep = embedding_filter(syn_emb, syn_protein, real_emb, real_protein)
    assert keep.tolist() == [True, False], "protein B's proposal was judged against A"


# --- conservation ------------------------------------------------------------------

def test_conservation_filter_is_an_explicit_stub():
    """It must fail loudly with instructions, never quietly pass everything."""
    with pytest.raises(NotImplementedError, match="MSA"):
        conservation_filter()
