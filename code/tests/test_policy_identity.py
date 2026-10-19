"""The controlled design has to fail loudly when it is not controlled.

The paper's central claim is that two labelling policies applied to identical generated
variants disagree on about half the labels. If the two runs ever stopped producing
identical variants, the disagreement rate would still compute and would still look
plausible, and it would no longer mean what the paper says. These tests require the check
to catch each way that can happen.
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

from scripts.verify_policy_identity import compare_features, compare_tables  # noqa: E402


def table(keys, sequences=None, labels=None) -> pd.DataFrame:
    n = len(keys)
    return pd.DataFrame({
        "protein_id": [k[0] for k in keys],
        "mutant": [k[1] for k in keys],
        "mutated_sequence": sequences if sequences is not None else ["ACDE"] * n,
        "label": labels if labels is not None else [0] * n,
    })


KEYS = [("P1", "A1G"), ("P1", "A1C"), ("P2", "D3A")]


class TestCompareTables:
    def test_identical_tables_raise_no_problem(self):
        problems, merged = compare_tables(table(KEYS), table(KEYS), "a", "b")
        assert problems == []
        assert len(merged) == 3

    def test_extra_variant_in_one_run_is_caught(self):
        b = table([*KEYS, ("P2", "D3G")])
        problems, _ = compare_tables(table(KEYS), b, "a", "b")
        assert any("membership differs" in p for p in problems)

    def test_a_missing_protein_is_called_out_as_desynchronising(self):
        # A protein absent from one run means its random draws were never consumed there,
        # so every protein generated afterwards differs too. That is worse than the
        # missing protein itself and the message has to say so.
        a = table(KEYS)
        b = table([k for k in KEYS if k[0] != "P2"])
        problems, _ = compare_tables(a, b, "a", "b")
        assert any("desynchronises" in p for p in problems)

    def test_differing_sequences_on_shared_keys_are_caught(self):
        a = table(KEYS, sequences=["ACDE", "ACDE", "ACDE"])
        b = table(KEYS, sequences=["ACDE", "AGDE", "ACDE"])
        problems, _ = compare_tables(a, b, "a", "b")
        assert any("different mutated" in p for p in problems)

    def test_label_disagreement_is_measured_on_shared_keys(self):
        a = table(KEYS, labels=[1, 1, 0])
        b = table(KEYS, labels=[0, 1, 0])
        _, merged = compare_tables(a, b, "a", "b")
        assert (merged["label_a"] != merged["label_b"]).mean() == pytest.approx(1 / 3)


class TestCompareFeatures:
    def write(self, path: Path, keys, zero_shot, emb=None):
        n = len(keys)
        emb = emb if emb is not None else np.zeros((n, 2), dtype=np.float32)
        np.savez(path,
                 protein_id=np.array([k[0] for k in keys]),
                 mutant=np.array([k[1] for k in keys]),
                 zero_shot=np.asarray(zero_shot, dtype=np.float32),
                 emb_mut=emb, emb_wt=emb, emb_pos=emb, emb_delta=emb)

    def test_identical_features_pass(self, tmp_path):
        for name in ("a.npz", "b.npz"):
            self.write(tmp_path / name, KEYS, [0.1, 0.2, 0.3])
        problems = compare_features(tmp_path / "a.npz", tmp_path / "b.npz")
        assert [p for p in problems if not p.startswith("__")] == []

    def test_a_different_zero_shot_score_is_caught(self, tmp_path):
        self.write(tmp_path / "a.npz", KEYS, [0.1, 0.2, 0.3])
        self.write(tmp_path / "b.npz", KEYS, [0.1, 0.9, 0.3])
        problems = compare_features(tmp_path / "a.npz", tmp_path / "b.npz")
        assert any("zero_shot" in p for p in problems)

    def test_a_different_embedding_is_caught(self, tmp_path):
        self.write(tmp_path / "a.npz", KEYS, [0.1, 0.2, 0.3])
        self.write(tmp_path / "b.npz", KEYS, [0.1, 0.2, 0.3],
                   emb=np.ones((3, 2), dtype=np.float32))
        problems = compare_features(tmp_path / "a.npz", tmp_path / "b.npz")
        assert any("emb_mut" in p for p in problems)

    def test_features_are_compared_by_key_not_by_row_order(self, tmp_path):
        # The feature extractor's row order follows its own grouping, so comparing by
        # position would report differences that are only reordering -- or, worse, miss
        # real ones.
        self.write(tmp_path / "a.npz", KEYS, [0.1, 0.2, 0.3])
        self.write(tmp_path / "b.npz", list(reversed(KEYS)), [0.3, 0.2, 0.1])
        problems = compare_features(tmp_path / "a.npz", tmp_path / "b.npz")
        assert [p for p in problems if not p.startswith("__")] == []


class TestCliExitStatus:
    def test_a_broken_identity_exits_nonzero(self, tmp_path):
        # A check that reports a failure and exits 0 is a check the pipeline ignores.
        table(KEYS).to_parquet(tmp_path / "a.parquet", index=False)
        table(KEYS, sequences=["ACDE", "AGDE", "ACDE"]).to_parquet(
            tmp_path / "b.parquet", index=False)
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "verify_policy_identity.py"),
             "--a", str(tmp_path / "a.parquet"), "--b", str(tmp_path / "b.parquet"),
             "--tag", "test_identity_broken"],
            capture_output=True, text=True, check=False, cwd=ROOT)
        assert result.returncode != 0
        assert "FAILED" in result.stdout + result.stderr
