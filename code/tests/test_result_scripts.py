"""Tests for the scripts that turn result files into numbers the manuscript quotes.

These had no coverage, which the passing test count concealed: the suite exercised
generation, training, significance and the deployment scorer, but not the four scripts
that produce the 12.1% contested-label figure, the contested-label sensitivity result, the
arm comparison tables, and the filtered feature files that one half of the grid is trained
on.

The emphasis here is on the failure modes that are *silent*. A script that crashes gets
noticed. A script that quietly selects the wrong rows, or returns a plausible number when
its input is missing, puts a wrong figure in a manuscript and says nothing.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.contested_analysis import substitution_class  # noqa: E402
from scripts.sensitivity_contested import evaluate  # noqa: E402

# --------------------------------------------------------------------------- fixtures

def write_features(path: Path, keys: list[tuple[str, str]], dim: int = 4) -> dict:
    """A feature npz with the same key set as the real ones, values made distinctive
    per row so a mis-selection shows up as a wrong value rather than a wrong count."""
    n = len(keys)
    rng = np.random.default_rng(0)
    data = {
        "protein_id": np.array([p for p, _ in keys]),
        "mutant": np.array([m for _, m in keys]),
        "label": np.array([i % 2 for i in range(n)]),
        "tier": np.array(["ultra_sparse"] * n),
        "zero_shot": np.arange(n, dtype=np.float32),
        "emb_mut": np.arange(n * dim, dtype=np.float32).reshape(n, dim),
        "emb_wt": rng.random((n, dim), dtype=np.float32),
        "emb_pos": rng.random((n, dim), dtype=np.float32),
        "emb_delta": rng.random((n, dim), dtype=np.float32),
    }
    np.savez_compressed(path, **data)
    return data


def run_subset(features: Path, keep: Path, out: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "subset_features.py"),
         "--features", str(features), "--keep", str(keep), "--out", str(out)],
        capture_output=True, text=True, check=False,
    )


# ------------------------------------------------------- subset_features.py selection

def test_subset_keeps_exactly_the_requested_rows_with_their_own_values(tmp_path):
    """The filtered arms are never featurised: they are selected out of the unfiltered
    file. If selection takes the right *number* of rows but the wrong ones, every
    downstream AUROC is wrong and nothing complains."""
    keys = [("P1", "A1C"), ("P1", "A2D"), ("P2", "G5W"), ("P2", "G6Y"), ("P3", "M9K")]
    full = write_features(tmp_path / "full.npz", keys)

    keep = [("P1", "A2D"), ("P3", "M9K")]
    pd.DataFrame(keep, columns=["protein_id", "mutant"]).to_parquet(tmp_path / "keep.parquet")

    result = run_subset(tmp_path / "full.npz", tmp_path / "keep.parquet", tmp_path / "out.npz")
    assert result.returncode == 0, result.stderr

    with np.load(tmp_path / "out.npz", allow_pickle=True) as z:
        got = {k: z[k] for k in z.files}

    assert list(zip(got["protein_id"], got["mutant"])) == keep
    # The values must travel with their own rows: row 1 and row 4 of the original.
    np.testing.assert_array_equal(got["emb_mut"], full["emb_mut"][[1, 4]])
    np.testing.assert_array_equal(got["zero_shot"], full["zero_shot"][[1, 4]])
    np.testing.assert_array_equal(got["label"], full["label"][[1, 4]])


def test_subset_selection_is_by_key_not_by_row_order(tmp_path):
    """The keep table arrives in whatever order the filter wrote it, which is not the
    feature file's order. Selection must be driven by the key."""
    keys = [("P1", "A1C"), ("P2", "G5W"), ("P3", "M9K")]
    full = write_features(tmp_path / "full.npz", keys)

    # Deliberately reversed relative to the feature file.
    pd.DataFrame([("P3", "M9K"), ("P1", "A1C")],
                 columns=["protein_id", "mutant"]).to_parquet(tmp_path / "keep.parquet")

    assert run_subset(tmp_path / "full.npz", tmp_path / "keep.parquet",
                      tmp_path / "out.npz").returncode == 0

    with np.load(tmp_path / "out.npz", allow_pickle=True) as z:
        got = {k: z[k] for k in z.files}

    # Output follows the feature file's order, carrying each row's own values.
    assert list(zip(got["protein_id"], got["mutant"])) == [("P1", "A1C"), ("P3", "M9K")]
    np.testing.assert_array_equal(got["emb_mut"], full["emb_mut"][[0, 2]])


def test_subset_refuses_when_the_filter_invented_a_variant(tmp_path):
    """The script's load-bearing assumption is that filters only ever *drop* proposals.
    If one ever altered a variant instead, reusing the features would silently attach one
    variant's embedding to another. That must fail loudly, not quietly."""
    write_features(tmp_path / "full.npz", [("P1", "A1C"), ("P2", "G5W")])
    pd.DataFrame([("P1", "A1C"), ("P9", "Q9Q")],
                 columns=["protein_id", "mutant"]).to_parquet(tmp_path / "keep.parquet")

    result = run_subset(tmp_path / "full.npz", tmp_path / "keep.parquet", tmp_path / "out.npz")
    assert result.returncode != 0
    assert "absent" in (result.stderr + result.stdout)
    assert not (tmp_path / "out.npz").exists()


def test_subset_of_everything_is_the_identity(tmp_path):
    keys = [("P1", "A1C"), ("P2", "G5W"), ("P3", "M9K")]
    full = write_features(tmp_path / "full.npz", keys)
    pd.DataFrame(keys, columns=["protein_id", "mutant"]).to_parquet(tmp_path / "keep.parquet")

    assert run_subset(tmp_path / "full.npz", tmp_path / "keep.parquet",
                      tmp_path / "out.npz").returncode == 0
    with np.load(tmp_path / "out.npz", allow_pickle=True) as z:
        for key, value in full.items():
            np.testing.assert_array_equal(z[key], value)


# ------------------------------------------- contested_analysis.py substitution classes

@pytest.mark.parametrize("mutant,expected", [
    ("D5E", "acidic (within class)"),      # Asp -> Glu, both acidic
    ("A5V", "hydrophobic (within class)"),  # Ala -> Val, both hydrophobic
    ("D5K", "acidic->basic"),               # charge reversal
    ("K5D", "basic->acidic"),               # and its mirror, which must not collapse
    ("S5L", "polar->hydrophobic"),
])
def test_substitution_class_reads_both_ends(mutant, expected):
    assert substitution_class(mutant) == expected


def test_substitution_class_is_directional():
    """`acidic->basic` and `basic->acidic` are different chemical events. A symmetric
    implementation would merge them and hide a real asymmetry in the contested set."""
    assert substitution_class("D5K") != substitution_class("K5D")


def test_substitution_class_handles_residues_outside_the_groups():
    # X is not in any group; the function must bucket it rather than raise.
    assert "other" in substitution_class("X5D")
    assert "other" in substitution_class("D5X")


def test_substitution_class_reads_multi_digit_positions():
    """Positions run into four digits in this benchmark. The class must come from the
    flanking residues regardless of how long the number between them is."""
    assert substitution_class("D1234E") == substitution_class("D5E")


# ----------------------------------------------- sensitivity_contested.py mask handling

def make_test_set(n: int = 8) -> dict:
    return {
        "protein_id": np.array([f"P{i // 2}" for i in range(n)]),
        "mutant": np.array([f"A{i}C" for i in range(n)]),
        "label": np.array([0, 1] * (n // 2)),
        "tier": np.array(["ultra_sparse"] * (n // 2) + ["sparse"] * (n // 2)),
    }


def test_evaluate_restricts_to_the_mask():
    """Dropping contested variants must actually change what is scored. If the mask were
    ignored the 'clean' column would equal the 'full' one and the sensitivity check would
    report reassuring nonsense."""
    test = make_test_set()
    # Labels alternate 0,1. The last pair is scored backwards, so the full set is
    # imperfectly separated and dropping that pair must visibly change the number.
    scores = np.array([0.1, 0.9, 0.2, 0.8, 0.3, 0.7, 0.95, 0.05])

    full = evaluate(test, scores, np.ones(8, bool))
    mask = np.ones(8, bool)
    mask[[6, 7]] = False
    clean = evaluate(test, scores, mask)

    assert full["all"] == pytest.approx(0.5625)
    assert clean["all"] == pytest.approx(1.0)


def test_evaluate_returns_nan_for_a_tier_the_mask_empties():
    """A tier with nothing left must be undefined, not 0.5. Imputing a coin-flip value
    would put a fabricated number into the manuscript's sensitivity table."""
    test = make_test_set()
    scores = np.linspace(0, 1, 8)
    mask = np.array([True] * 4 + [False] * 4)  # removes every `sparse` variant

    out = evaluate(test, scores, mask)
    assert np.isnan(out["sparse"])
    assert not np.isnan(out["ultra_sparse"])


def test_evaluate_returns_nan_when_the_mask_leaves_one_class():
    """Single-class AUROC is undefined. It must propagate as NaN rather than raise."""
    test = make_test_set()
    scores = np.linspace(0, 1, 8)
    mask = test["label"] == 1  # all positives

    out = evaluate(test, scores, mask)
    assert np.isnan(out["all"])


# ------------------------------------------------------------- compare_arms.py guards

def test_compare_arms_refuses_a_missing_arm(tmp_path, monkeypatch):
    """A missing metrics file must stop the comparison. Treating it as absent-and-fine
    would silently drop an arm from the table that the caller asked for."""
    import scripts.compare_arms as ca

    monkeypatch.setattr(ca, "TABLES", tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        ca.load_arm("an_arm_that_was_never_run")
    assert "an_arm_that_was_never_run" in str(excinfo.value)


def test_noise_floor_is_none_without_the_clinvar_cross_check(tmp_path, monkeypatch):
    """Absent ClinVar outputs must give None, so the caller omits the floor, rather than
    0.0, which would read as 'the labels are perfect'."""
    import scripts.compare_arms as ca

    monkeypatch.setattr(ca, "PROCESSED", tmp_path)
    assert ca.noise_floor() is None


def test_noise_floor_is_the_contested_fraction(tmp_path, monkeypatch):
    import scripts.compare_arms as ca

    monkeypatch.setattr(ca, "PROCESSED", tmp_path)
    pd.DataFrame({"mutant": [f"A{i}C" for i in range(3)]}).to_parquet(
        tmp_path / "clinvar_contested.parquet")
    pd.DataFrame({"mutant": [f"A{i}C" for i in range(12)]}).to_parquet(
        tmp_path / "clinvar_overlap.parquet")

    assert ca.noise_floor() == pytest.approx(0.25)
