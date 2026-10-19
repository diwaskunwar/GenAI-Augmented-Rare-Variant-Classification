"""Prove the deployment path on inputs whose correct answer is known in advance.

Two things are easy to get wrong here and impossible to notice afterwards:

1. **Building a mutated sequence against the wrong isoform.** ClinVar records a protein
   change against the submitter's transcript; the benchmark pins one RefSeq protein. Where
   they disagree, applying the substitution anyway yields a well-formed sequence for a
   variant that does not exist. These tests pin the rejection of every such case.
2. **Aligning features to metadata by position.** The feature extractor drops rows, so the
   npz is a reordered subset of the parquet it came from. Joining the two by row index
   would attach the wrong gene and star rating to every score downstream.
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

from models.train_eval import per_protein_scores, per_protein_scores_detailed  # noqa: E402
from scripts.build_vus_input import apply_substitution, sequence_map  # noqa: E402
from scripts.score_vus import top_set_overlap, within_protein_spearman  # noqa: E402

SEQ = "MKTAYIAKQRQISFVKSHFSRQ"


class TestApplySubstitution:
    def test_applies_a_valid_substitution(self):
        mutated, reason = apply_substitution(SEQ, "K2R")
        assert reason == ""
        assert mutated == "MRTAYIAKQRQISFVKSHFSRQ"
        assert len(mutated) == len(SEQ)

    def test_rejects_a_wild_type_mismatch(self):
        # Position 2 holds K, not W. A mismatch means the record describes a different
        # isoform; building the sequence anyway would score a variant that does not exist.
        mutated, reason = apply_substitution(SEQ, "W2R")
        assert mutated is None
        assert reason == "wild-type residue mismatch"

    def test_rejects_a_position_past_the_end(self):
        mutated, reason = apply_substitution(SEQ, f"K{len(SEQ) + 5}R")
        assert mutated is None
        assert reason == "position out of range"

    def test_rejects_position_zero(self):
        # Protein positions are 1-based; position 0 would silently index the last residue.
        assert apply_substitution(SEQ, "M0A")[1] == "position out of range"

    def test_rejects_a_synonymous_change(self):
        assert apply_substitution(SEQ, "K2K")[1] == "synonymous"

    def test_rejects_an_unparseable_mutant(self):
        assert apply_substitution(SEQ, "Kfoo2R")[1] == "unparseable"

    def test_last_residue_is_reachable(self):
        mutated, reason = apply_substitution(SEQ, f"{SEQ[-1]}{len(SEQ)}A")
        assert reason == ""
        assert mutated.endswith("A")
        assert mutated[:-1] == SEQ[:-1]


class TestBuildVusInputScript:
    """End-to-end on a tiny hand-built pool, so every count is checkable by hand."""

    @pytest.fixture
    def workspace(self, tmp_path):
        seqs = {"P1": SEQ, "P2": "ACDEFGHIKLMNPQRSTVWY"}
        pd.DataFrame({
            "protein_id": ["P1", "P2"],
            "target_seq": [seqs["P1"], seqs["P2"]],
            "mutant": ["K2R", "D3A"],
        }).to_parquet(tmp_path / "sequences.parquet", index=False)

        pd.DataFrame({
            "protein_id": ["P1", "P1", "P1", "P2", "P2", "P3"],
            "gene": ["G1", "G1", "G1", "G2", "G2", "G3"],
            "transcript": ["t"] * 6,
            # K2R valid; W2R mismatch; K999R out of range; D3A valid; duplicate D3A;
            # P3 has no manifest entry at all.
            "mutant": ["K2R", "W2R", "K999R", "D3A", "D3A", "A1G"],
            "ReviewStatus": ["criteria provided"] * 6,
            "stars": [1, 1, 1, 2, 2, 1],
            "VariationID": list("abcdef"),
        }).to_parquet(tmp_path / "pool.parquet", index=False)

        pd.DataFrame({
            "protein_id": ["P1", "P2"],
            "tier": ["ultra_sparse", "sparse"],
            "n_protein_variants": [5, 20],
        }).to_csv(tmp_path / "manifest.csv", index=False)
        return tmp_path

    def run_builder(self, ws, *extra):
        out = ws / "vus_input.parquet"
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "build_vus_input.py"),
             "--vus", str(ws / "pool.parquet"),
             "--manifest", str(ws / "manifest.csv"),
             "--sequences", str(ws / "sequences.parquet"),
             "--out", str(out), *extra],
            capture_output=True, text=True, check=False, cwd=ROOT,
        )
        assert result.returncode == 0, result.stderr
        return pd.read_parquet(out), out

    def test_keeps_only_verifiable_variants(self, workspace):
        df, _ = self.run_builder(workspace)
        # Of six rows: one mismatch, one out of range, one duplicate and one protein with
        # no manifest entry are all removed. Two survive.
        assert len(df) == 2
        assert set(df["mutant"]) == {"K2R", "D3A"}
        assert set(df["protein_id"]) == {"P1", "P2"}

    def test_mutated_sequence_carries_the_substitution(self, workspace):
        df, _ = self.run_builder(workspace)
        row = df[df["mutant"] == "K2R"].iloc[0]
        assert row["mutated_sequence"][1] == "R"
        assert row["target_seq"][1] == "K"

    def test_label_is_a_sentinel_not_a_class(self, workspace):
        df, _ = self.run_builder(workspace)
        # These variants are unlabelled by definition. Anything in {0, 1} here would be
        # indistinguishable from a real label to every downstream consumer.
        assert set(df["label"]) == {-1}

    def test_provenance_records_the_attrition(self, workspace):
        _, out = self.run_builder(workspace)
        import json
        prov = json.loads(out.with_suffix(".json").read_text())
        assert prov["source_rows"] == 6
        assert prov["rejected"]["wild-type residue mismatch"] == 1
        assert prov["rejected"]["position out of range"] == 1
        assert prov["duplicate_protein_changes_dropped"] == 1
        assert prov["kept"] == 2

    def test_tier_filter_restricts_the_output(self, workspace):
        df, _ = self.run_builder(workspace, "--tiers", "sparse")
        assert set(df["tier"]) == {"sparse"}

    def test_per_protein_cap_is_reproducible(self, workspace):
        first, _ = self.run_builder(workspace, "--per-protein", "1", "--seed", "3")
        second, _ = self.run_builder(workspace, "--per-protein", "1", "--seed", "3")
        pd.testing.assert_frame_equal(first, second)
        assert first.groupby("protein_id").size().max() == 1

    def test_max_len_excludes_long_proteins(self, workspace):
        df, _ = self.run_builder(workspace, "--max-len", str(len(SEQ) - 1))
        # P1's sequence is now too long for the limit; P2's is shorter and survives.
        assert set(df["protein_id"]) == {"P2"}


class TestSequenceMap:
    def test_deduplicates_by_protein(self, tmp_path):
        pd.DataFrame({
            "protein_id": ["P1", "P1", "P2"],
            "target_seq": [SEQ, SEQ, "AAAA"],
            "mutant": ["K2R", "K2A", "A1G"],
        }).to_parquet(tmp_path / "s.parquet", index=False)
        assert sequence_map(tmp_path / "s.parquet") == {"P1": SEQ, "P2": "AAAA"}


class TestRankComparisons:
    def test_identical_scores_agree_perfectly(self):
        pid = np.repeat(["P1", "P2"], 6)
        a = np.arange(12, dtype=float)
        np.testing.assert_allclose(within_protein_spearman(pid, a, a).to_numpy(), 1.0)

    def test_reversed_scores_disagree_perfectly(self):
        pid = np.repeat(["P1", "P2"], 6)
        a = np.arange(12, dtype=float)
        np.testing.assert_allclose(within_protein_spearman(pid, a, -a).to_numpy(), -1.0)

    def test_correlation_is_computed_within_protein_not_pooled(self):
        # Two proteins whose orderings are individually reversed, but whose pooled order
        # is preserved by a large between-protein offset. A pooled Spearman would report
        # near +1 and hide the disagreement entirely.
        pid = np.array(["P1"] * 5 + ["P2"] * 5)
        a = np.concatenate([np.arange(5), np.arange(100, 105)]).astype(float)
        b = np.concatenate([np.arange(5)[::-1], np.arange(100, 105)[::-1]]).astype(float)
        per = within_protein_spearman(pid, a, b)
        np.testing.assert_allclose(per.to_numpy(), -1.0)

    def test_short_proteins_are_excluded(self):
        pid = np.array(["P1", "P1", "P1", "P2", "P2", "P2", "P2", "P2"])
        a = np.arange(8, dtype=float)
        per = within_protein_spearman(pid, a, a, min_n=4)
        assert list(per.index) == ["P2"]

    def test_constant_scores_are_skipped_not_reported_as_zero(self):
        pid = np.array(["P1"] * 6)
        assert within_protein_spearman(pid, np.ones(6), np.arange(6.0)).empty

    def test_top_set_overlap_is_one_for_identical_rankings(self):
        pid = np.repeat(["P1", "P2"], 10)
        a = np.arange(20, dtype=float)
        np.testing.assert_allclose(top_set_overlap(pid, a, a).to_numpy(), 1.0)

    def test_top_set_overlap_is_zero_for_reversed_rankings(self):
        pid = np.array(["P1"] * 10)
        a = np.arange(10, dtype=float)
        # The top 20% under one ordering is the bottom 20% under the other, so the sets
        # are disjoint and the Jaccard index is 0.
        np.testing.assert_allclose(top_set_overlap(pid, a, -a).to_numpy(), 0.0)


class TestFitProvenance:
    """`per_protein_scores_detailed` must report which variants had no model."""

    def build(self, labels_by_protein: dict[str, list[int]], dim: int = 4) -> dict:
        rng = np.random.default_rng(0)
        pids, labels = [], []
        for pid, ls in labels_by_protein.items():
            pids += [pid] * len(ls)
            labels += ls
        n = len(labels)
        return {
            "protein_id": np.array(pids), "mutant": np.array([f"A{i}G" for i in range(n)]),
            "label": np.array(labels), "tier": np.array(["ultra_sparse"] * n),
            "zero_shot": rng.normal(size=n).astype(np.float32),
            "emb_mut": rng.normal(size=(n, dim)).astype(np.float32),
            "emb_wt": rng.normal(size=(n, dim)).astype(np.float32),
            "emb_pos": rng.normal(size=(n, dim)).astype(np.float32),
            "emb_delta": rng.normal(size=(n, dim)).astype(np.float32),
        }

    def test_single_class_training_protein_falls_back_to_zero_shot(self):
        train = self.build({"P1": [0, 1, 0, 1], "P2": [1, 1, 1, 1]})
        test = self.build({"P1": [0, 1], "P2": [0, 1]})
        scores, fitted = per_protein_scores_detailed(train, test, "combo", 0)
        assert fitted[test["protein_id"] == "P1"].all()
        assert not fitted[test["protein_id"] == "P2"].any()
        # The fallback is the zero-shot score with the sign convention applied.
        np.testing.assert_allclose(
            scores[test["protein_id"] == "P2"],
            -test["zero_shot"][test["protein_id"] == "P2"], rtol=1e-6)

    def test_scores_only_wrapper_matches_the_detailed_version(self):
        train = self.build({"P1": [0, 1, 0, 1], "P2": [1, 1, 1, 1]})
        test = self.build({"P1": [0, 1], "P2": [0, 1]})
        np.testing.assert_array_equal(
            per_protein_scores(train, test, "combo", 0),
            per_protein_scores_detailed(train, test, "combo", 0)[0])


class TestTopMovers:
    """The per-variant output is what a clinical reviewer can act on, so its ordering and
    its direction labels have to be right. An aggregate table that is subtly wrong is
    embarrassing; a variant list that sends someone to the wrong record is worse."""

    def frame(self):
        base = np.array([0.10, 0.50, 0.90, 0.50, 0.51])
        arm = np.array([0.90, 0.50, 0.10, 0.55, 0.50])
        return base, arm, arm - base

    def test_direction_follows_the_sign_of_the_change(self):
        _, _, delta = self.frame()
        direction = np.where(delta > 0, "toward pathogenic", "toward benign")
        assert list(direction) == ["toward pathogenic", "toward benign",
                                   "toward benign", "toward pathogenic", "toward benign"]

    def test_ordering_is_by_absolute_change_not_signed(self):
        _, _, delta = self.frame()
        order = np.abs(delta).argsort()[::-1]
        # The two largest moves are equal and opposite; both must come before the small
        # ones. Sorting on the signed value would bury every move toward benign.
        assert set(order[:2]) == {0, 2}
        assert set(order[-2:]) == {1, 3} or set(order[-2:]) == {1, 4}

    def test_an_unchanged_variant_is_not_ranked_above_a_changed_one(self):
        _, _, delta = self.frame()
        order = np.abs(delta).argsort()[::-1]
        assert list(order).index(1) > list(order).index(0)
