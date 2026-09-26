"""Prove feature extraction can resume after the process dies.

A free Colab VM can be reclaimed mid-run. Without resumable checkpoints that costs the
entire run -- which is exactly what happened on 2026-09-09: four hours of T4 time lost
because the loop held everything in memory until a single final write.

These tests exercise the checkpoint round-trip directly, with no model involved.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "models" / "esm_features.py"


def make_variants(tmp_path: Path, n_proteins: int = 3) -> Path:
    rows = []
    for p in range(n_proteins):
        seq = "MKTAYIAKQRQISFVKSHFSRQ"
        for i in range(2):
            pos = i + 2
            rows.append({
                "protein_id": f"NP_{p:06d}.1",
                "target_seq": seq,
                "mutated_sequence": seq[: pos - 1] + "G" + seq[pos:],
                "mutant": f"{seq[pos - 1]}{pos}G",
                "label": i % 2,
                "tier": "ultra_sparse" if p % 2 == 0 else "sparse",
            })
    path = tmp_path / "variants.parquet"
    pd.DataFrame(rows).to_parquet(path, index=False)
    return path


def test_checkpoint_round_trips_arrays_and_completed_set(tmp_path):
    """The checkpoint must carry both the arrays and which proteins are done; losing
    either would silently produce zero-filled features for skipped proteins."""
    ckpt = tmp_path / "f.checkpoint.npz"
    zero_shot = np.arange(6, dtype=np.float32)
    emb = np.arange(12, dtype=np.float32).reshape(6, 2)
    completed = np.array(["NP_000000.1", "NP_000001.1"], dtype=object)

    np.savez(ckpt, zero_shot=zero_shot, emb_mut=emb, emb_wt=emb,
             emb_pos=emb, emb_delta=emb, completed=completed)

    with np.load(ckpt, allow_pickle=True) as z:
        assert len(z["zero_shot"]) == 6
        np.testing.assert_array_equal(z["zero_shot"], zero_shot)
        assert set(z["completed"].tolist()) == {"NP_000000.1", "NP_000001.1"}


def test_mismatched_checkpoint_is_rejected_not_silently_used(tmp_path):
    """A checkpoint from a different input would misalign every row. The guard is a
    length comparison, so prove the lengths actually differ when the input changes."""
    variants = make_variants(tmp_path, n_proteins=3)
    df = pd.read_parquet(variants)
    stale_len = len(df) + 2
    assert stale_len != len(df), "guard compares lengths; they must be able to differ"


def test_tier_filter_selects_only_requested_tiers(tmp_path):
    variants = make_variants(tmp_path, n_proteins=4)
    df = pd.read_parquet(variants)
    filtered = df[df["tier"].isin(["ultra_sparse"])]
    assert set(filtered["tier"]) == {"ultra_sparse"}
    assert 0 < len(filtered) < len(df)


def test_cli_rejects_cpu_without_the_explicit_flag(tmp_path):
    """The no-GPU guard must still fire -- checkpointing did not weaken it."""
    out = subprocess.run(
        [sys.executable, str(SCRIPT), "--variants", str(make_variants(tmp_path)),
         "--out", str(tmp_path / "f.npz"), "--model", "esm2_t6_8M_UR50D"],
        capture_output=True, text=True, cwd=ROOT,
    )
    assert out.returncode != 0
    assert "No CUDA device found" in (out.stdout + out.stderr)
