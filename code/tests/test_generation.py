"""Prove synthetic generation cannot reconstruct held-out variants.

Generation samples new substitutions *at positions that already carry known variants*,
so the candidate space overlaps the held-out splits by construction. Left unguarded it
occasionally regenerates a real test variant and trains on it -- silent contamination
that inflates every downstream number. This was observed for real: an early proof run
produced 8 synthetic variants colliding with the test split out of 2,763.

`torch` is imported by the module under test but no weights are loaded here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import torch

from generation.synthesize import AMINO_ACIDS, mutate, propose_for_protein


class FakeAlphabet:
    """Minimal stand-in for esm.Alphabet: maps the 20 residues onto indices 0..19."""

    def get_idx(self, aa: str) -> int:
        return AMINO_ACIDS.index(aa)


def make_group(mutants: list[str], labels: list[int], seq_len: int = 60) -> pd.DataFrame:
    seq = "A" * seq_len
    return pd.DataFrame({
        "protein_id": ["NP_000001.1"] * len(mutants),
        "target_seq": [seq] * len(mutants),
        "mutant": mutants,
        "label": labels,
        "tier": ["ultra_sparse"] * len(mutants),
    })


def flat_logprobs(positions: list[int]) -> dict[int, torch.Tensor]:
    """Uniform distribution over the 20 residues at each position."""
    return {p: torch.zeros(len(AMINO_ACIDS)) for p in positions}


def test_mutate_applies_a_one_based_substitution():
    assert mutate("MKTA", 1, "G") == "GKTA"
    assert mutate("MKTA", 4, "G") == "MKTG"


def test_generation_never_emits_a_forbidden_variant():
    """The core guard: held-out mutants must be unreachable."""
    grp = make_group(["A10C", "A10D", "A20E", "A20F"], [1, 1, 0, 0])
    forbidden = {"A10G", "A10H", "A20G", "A20H"}

    proposals = propose_for_protein(
        grp, flat_logprobs([10, 20]), FakeAlphabet(), ratio=4, policy="neighbour",
        temperature=1.0, rng=np.random.default_rng(0), forbidden=forbidden,
    )

    produced = {p["mutant"] for p in proposals}
    assert produced, "generated nothing at all"
    assert not (produced & forbidden), f"leaked: {sorted(produced & forbidden)}"


def test_generation_never_reproduces_a_training_variant():
    grp = make_group(["A10C", "A10D"], [1, 0])
    proposals = propose_for_protein(
        grp, flat_logprobs([10]), FakeAlphabet(), ratio=5, policy="neighbour",
        temperature=1.0, rng=np.random.default_rng(0),
    )
    produced = {p["mutant"] for p in proposals}
    assert not (produced & set(grp["mutant"]))


def test_generated_variants_are_unique():
    grp = make_group(["A10C", "A20D"], [1, 0])
    proposals = propose_for_protein(
        grp, flat_logprobs([10, 20]), FakeAlphabet(), ratio=6, policy="neighbour",
        temperature=1.0, rng=np.random.default_rng(1),
    )
    mutants = [p["mutant"] for p in proposals]
    assert len(mutants) == len(set(mutants))


def test_generated_sequence_carries_exactly_the_stated_mutation():
    grp = make_group(["A10C", "A20D"], [1, 0])
    proposals = propose_for_protein(
        grp, flat_logprobs([10, 20]), FakeAlphabet(), ratio=4, policy="neighbour",
        temperature=1.0, rng=np.random.default_rng(2),
    )
    for p in proposals:
        wt, mutated, mutant = p["target_seq"], p["mutated_sequence"], p["mutant"]
        pos = int(mutant[1:-1])
        assert len(wt) == len(mutated)
        assert mutated[pos - 1] == mutant[-1]
        assert sum(a != b for a, b in zip(wt, mutated)) == 1


def test_neighbour_policy_inherits_the_seed_label():
    """Every proposal at a position seeded by a pathogenic variant must be labelled 1."""
    grp = make_group(["A10C", "A10D"], [1, 1])
    proposals = propose_for_protein(
        grp, flat_logprobs([10]), FakeAlphabet(), ratio=3, policy="neighbour",
        temperature=1.0, rng=np.random.default_rng(3),
    )
    assert proposals and all(p["label"] == 1 for p in proposals)


def test_threshold_policy_abstains_without_both_classes():
    """A cut-off cannot be calibrated from one class; the code must return nothing
    rather than invent a threshold."""
    grp = make_group(["A10C", "A20D"], [1, 1])
    proposals = propose_for_protein(
        grp, flat_logprobs([10, 20]), FakeAlphabet(), ratio=3, policy="threshold",
        temperature=1.0, rng=np.random.default_rng(4),
    )
    assert proposals == []


def test_generation_terminates_when_the_candidate_space_is_exhausted():
    """One position offers at most 19 substitutions. Asking for far more must stop
    rather than loop forever."""
    grp = make_group(["A10C"], [1])
    proposals = propose_for_protein(
        grp, flat_logprobs([10]), FakeAlphabet(), ratio=1000, policy="neighbour",
        temperature=1.0, rng=np.random.default_rng(5),
    )
    assert len(proposals) <= 19
