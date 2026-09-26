"""Prove the ESM token-indexing convention the feature code relies on.

``esm_features.py`` and ``synthesize.py`` both write ``tokens[row, pos] = mask_idx``
where ``pos`` is a 1-based sequence position. That is only correct if ESM's batch
converter prepends exactly one BOS token, making token index ``i`` correspond to
sequence position ``i``. An off-by-one here would silently score the wrong residue
for every variant in the project and nothing would crash.

These tests check that convention directly against the real ESM alphabet. They need
no model weights and no network: ``esm.Alphabet.from_architecture`` is pure Python.
"""

from __future__ import annotations

import esm
import pytest
import torch

SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"


@pytest.fixture(scope="module")
def alphabet():
    return esm.Alphabet.from_architecture("ESM-1b")


def test_bos_is_prepended_and_eos_appended(alphabet):
    """The indexing assumption rests on exactly one leading special token."""
    assert alphabet.prepend_bos is True
    assert alphabet.append_eos is True


def test_token_index_equals_one_based_position(alphabet):
    """tokens[0, i] is the residue at 1-based position i of the sequence."""
    _, _, tokens = alphabet.get_batch_converter()([("s", SEQ)])

    assert tokens.shape == (1, len(SEQ) + 2), "expected BOS + sequence + EOS"
    assert tokens[0, 0].item() == alphabet.cls_idx
    assert tokens[0, len(SEQ) + 1].item() == alphabet.eos_idx

    for pos in range(1, len(SEQ) + 1):
        expected = alphabet.get_idx(SEQ[pos - 1])
        assert tokens[0, pos].item() == expected, f"mismatch at 1-based position {pos}"


def test_masking_a_position_hides_that_residue_only(alphabet):
    """Writing mask_idx at tokens[row, pos] must blank exactly the intended residue."""
    _, _, tokens = alphabet.get_batch_converter()([("s", SEQ)])
    original = tokens.clone()
    pos = 7

    tokens[0, pos] = alphabet.mask_idx

    assert tokens[0, pos].item() == alphabet.mask_idx
    untouched = torch.cat([tokens[0, :pos], tokens[0, pos + 1 :]])
    expected = torch.cat([original[0, :pos], original[0, pos + 1 :]])
    assert torch.equal(untouched, expected), "masking altered a position it should not"


def test_representation_slice_drops_special_tokens(alphabet):
    """`embed()` slices reps[1:len(seq)+1]; prove that window is the residues.

    Uses the token tensor as a stand-in for the representation tensor -- the slicing
    arithmetic is identical and is what the test is about.
    """
    _, _, tokens = alphabet.get_batch_converter()([("s", SEQ)])
    residues = tokens[0, 1 : len(SEQ) + 1]

    assert len(residues) == len(SEQ)
    assert alphabet.cls_idx not in residues.tolist()
    assert alphabet.eos_idx not in residues.tolist()
    decoded = "".join(alphabet.get_tok(int(t)) for t in residues)
    assert decoded == SEQ


def test_all_twenty_standard_amino_acids_are_in_the_alphabet(alphabet):
    """`synthesize.py` samples over AMINO_ACIDS; every one must be a real token."""
    from generation.synthesize import AMINO_ACIDS

    assert len(AMINO_ACIDS) == 20
    assert len(set(AMINO_ACIDS)) == 20
    for aa in AMINO_ACIDS:
        idx = alphabet.get_idx(aa)
        assert idx != alphabet.unk_idx, f"{aa} is not in the ESM alphabet"
        assert alphabet.get_tok(idx) == aa
