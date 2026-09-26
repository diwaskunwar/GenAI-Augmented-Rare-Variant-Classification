"""Prove the train/val/test splits are sound.

Data leakage is the failure mode that silently inflates every number in the paper, and
it is invisible unless checked directly. These tests run against the real split files
produced by ``scripts/build_splits.py``, not a fixture, so they verify the artefacts
that the experiments will actually consume.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
SPLITS = ("train", "val", "test")

TIER_BOUNDS = {
    "ultra_sparse": (0, 10),
    "sparse": (11, 30),
    "moderate": (31, 100),
    "rich": (101, 10**9),
}


@pytest.fixture(scope="module")
def splits() -> dict[str, pd.DataFrame]:
    missing = [s for s in SPLITS if not (PROCESSED / f"variants_{s}.parquet").exists()]
    if missing:
        pytest.skip(f"run scripts/build_splits.py first (missing: {missing})")
    return {s: pd.read_parquet(PROCESSED / f"variants_{s}.parquet") for s in SPLITS}


@pytest.fixture(scope="module")
def manifest() -> pd.DataFrame:
    if not (PROCESSED / "protein_manifest.csv").exists():
        pytest.skip("run scripts/build_splits.py first")
    return pd.read_csv(PROCESSED / "protein_manifest.csv")


def keys(df: pd.DataFrame) -> set[tuple[str, str]]:
    return set(zip(df["protein_id"], df["mutant"]))


def test_no_variant_appears_in_two_splits(splits):
    """The core leakage check: (protein, mutant) is unique across all three files."""
    train, val, test = (keys(splits[s]) for s in SPLITS)
    assert not (train & test), f"{len(train & test)} variants leak between train and test"
    assert not (train & val), f"{len(train & val)} variants leak between train and val"
    assert not (val & test), f"{len(val & test)} variants leak between val and test"


def test_no_duplicate_variants_within_a_split(splits):
    for name, df in splits.items():
        dupes = df.duplicated(subset=["protein_id", "mutant"]).sum()
        assert dupes == 0, f"{dupes} duplicated variants inside {name}"


def test_mutated_sequence_matches_the_stated_mutation(splits):
    """Guards against a corrupted join: the sequence must actually carry the variant.

    Checked on a sample per split -- the full check is O(sequence length) per row and
    the point is to catch systematic corruption, which a sample exposes immediately.
    """
    for name, df in splits.items():
        sample = df.sample(min(400, len(df)), random_state=0)
        for target, mutated, mutant in zip(
            sample["target_seq"], sample["mutated_sequence"], sample["mutant"]
        ):
            wt_aa, pos, mt_aa = mutant[0], int(mutant[1:-1]), mutant[-1]
            assert len(target) == len(mutated), f"{name}: length changed for {mutant}"
            assert target[pos - 1] == wt_aa, f"{name}: wild-type residue wrong for {mutant}"
            assert mutated[pos - 1] == mt_aa, f"{name}: mutant residue wrong for {mutant}"
            differing = [i for i, (a, b) in enumerate(zip(target, mutated)) if a != b]
            assert differing == [pos - 1], f"{name}: {mutant} changes {len(differing)} positions"


def test_every_test_protein_is_also_in_train(splits):
    """Splits are within-protein by design: a test protein with no training data
    would silently become a cross-protein generalisation task instead."""
    train_proteins = set(splits["train"]["protein_id"])
    test_proteins = set(splits["test"]["protein_id"])
    orphans = test_proteins - train_proteins
    assert not orphans, f"{len(orphans)} test proteins have no training variants"


def test_tier_assignment_matches_its_own_bounds(splits, manifest):
    for tier, (lo, hi) in TIER_BOUNDS.items():
        counts = manifest.loc[manifest["tier"] == tier, "n_protein_variants"]
        if counts.empty:
            continue
        assert counts.min() >= lo, f"{tier} contains a protein with {counts.min()} variants"
        assert counts.max() <= hi, f"{tier} contains a protein with {counts.max()} variants"


def test_each_protein_has_one_tier(splits):
    combined = pd.concat(splits.values())
    per_protein = combined.groupby("protein_id")["tier"].nunique()
    assert (per_protein == 1).all(), "a protein was assigned to more than one tier"


def test_labels_are_binary_and_both_present(splits):
    for name, df in splits.items():
        assert set(df["label"].unique()) <= {0, 1}, f"{name} has a non-binary label"
        assert df["label"].nunique() == 2, f"{name} is single-class"


def test_minimum_variant_threshold_was_applied(manifest):
    assert manifest["n_protein_variants"].min() >= 4, (
        "build_splits.py --min-variants was not applied"
    )


def test_split_sizes_are_within_the_requested_proportions(splits):
    """Roughly 20% test / 15% val, allowing slack for the per-protein rounding that
    guarantees each tiny protein still contributes a test example."""
    total = sum(len(df) for df in splits.values())
    test_frac = len(splits["test"]) / total
    val_frac = len(splits["val"]) / total
    assert 0.15 <= test_frac <= 0.30, f"test fraction {test_frac:.3f} out of range"
    assert 0.10 <= val_frac <= 0.25, f"val fraction {val_frac:.3f} out of range"
