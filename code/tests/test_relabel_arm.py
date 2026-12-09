"""The label swap that builds one policy's arm from the other's features.

It is only valid if the two arms hold the same molecules, so the guard matters as much
as the swap: a mismatch must refuse rather than write a half-relabelled arm.
"""

from __future__ import annotations

import numpy as np
import pytest

from scripts.relabel_arm import relabel


def arm(labels, mutants=("A1C", "A2D", "A3E")):
    n = len(labels)
    return {"protein_id": np.array(["P1"] * n, dtype=object),
            "mutant": np.array(mutants[:n], dtype=object),
            "label": np.array(labels), "emb_mut": np.arange(n * 2.0).reshape(n, 2)}


def test_swaps_labels_and_nothing_else():
    feats = arm([1, 0, 0])
    out = relabel(feats, donor=arm([1, 1, 0]), check=arm([1, 0, 0]))
    assert out["label"].tolist() == [1, 1, 0]
    assert np.array_equal(out["emb_mut"], feats["emb_mut"])


def test_swap_follows_keys_not_row_order():
    feats = arm([0, 1], mutants=("A2D", "A1C"))
    out = relabel(feats, donor=arm([1, 0], mutants=("A1C", "A2D")),
                  check=arm([1, 0], mutants=("A1C", "A2D")))
    assert out["label"].tolist() == [0, 1]


def test_refuses_when_check_labels_disagree():
    with pytest.raises(SystemExit):
        relabel(arm([1, 0, 0]), donor=arm([1, 1, 0]), check=arm([0, 0, 0]))


def test_refuses_when_molecules_differ():
    with pytest.raises(SystemExit):
        relabel(arm([1, 0, 0]), donor=arm([1, 1]), check=arm([1, 0, 0]))
