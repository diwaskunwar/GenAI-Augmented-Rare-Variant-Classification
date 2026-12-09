"""Prove the uncertainty machinery reports what it claims.

These statistics are the basis for the paper's central correction -- that a pooled gain
vanishes when measured per gene -- so they need to be right. Each test pins a property
against data whose answer is known by construction.
"""

from __future__ import annotations

import numpy as np
import pytest

from scripts.significance import bootstrap_ci, paired_test, per_protein_auroc, pratt_p


def make_test(n_proteins: int, per_protein: int, separable: bool, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    pid, label, tier = [], [], []
    for p in range(n_proteins):
        for i in range(per_protein):
            pid.append(f"NP_{p:04d}")
            label.append(i % 2)
            tier.append("ultra_sparse")
    label = np.array(label)
    return {"protein_id": np.array(pid), "label": label, "tier": np.array(tier),
            "scores": (label + rng.normal(0, 0.01, len(label)) if separable
                       else rng.normal(0, 1, len(label)))}


def test_per_protein_auroc_is_perfect_on_separable_scores():
    d = make_test(6, 4, separable=True)
    per = per_protein_auroc(d, d["scores"])
    assert len(per) == 6
    assert all(v == pytest.approx(1.0) for v in per.values())


def test_single_class_proteins_are_excluded_not_imputed():
    """A gene whose held-out variants are all one class has no defined AUROC. Silently
    imputing 0.5 there would drag every average toward chance."""
    d = make_test(3, 4, separable=True)
    d["label"] = np.ones_like(d["label"])          # every variant one class
    assert per_protein_auroc(d, d["scores"]) == {}


def test_bootstrap_interval_brackets_the_point_estimate():
    from models.train_eval import safe_auroc
    d = make_test(20, 6, separable=True)
    mask = np.ones(len(d["label"]), bool)
    lo, hi = bootstrap_ci(d, d["scores"], mask, 200, np.random.default_rng(0))
    point = safe_auroc(d["label"], d["scores"])
    assert lo <= point <= hi


def test_bootstrap_resamples_proteins_not_variants():
    """Resampling variants would ignore clustering and give a far tighter interval.
    With few proteins but many variants each, a protein-level bootstrap must stay wide.
    """
    d = make_test(4, 60, separable=False, seed=3)
    mask = np.ones(len(d["label"]), bool)
    lo, hi = bootstrap_ci(d, d["scores"], mask, 300, np.random.default_rng(1))
    assert (hi - lo) > 0.02, "interval implausibly tight for 4 clustered proteins"


def test_too_few_proteins_returns_nan_rather_than_a_fake_interval():
    d = make_test(2, 4, separable=True)
    mask = np.ones(len(d["label"]), bool)
    lo, hi = bootstrap_ci(d, d["scores"], mask, 100, np.random.default_rng(0))
    assert np.isnan(lo) and np.isnan(hi)


def test_pooled_and_per_protein_can_disagree():
    """The paper's central correction depends on these two averages being able to move
    in opposite directions. Construct a case where they demonstrably do, so the
    phenomenon is known to be real rather than an artefact of our scoring.

    Two genes sit at different score offsets. Within each gene the ranking is wrong, so
    per-gene AUROC is 0 for both. Pooled, the offset between genes dominates and the
    ranking looks better than chance -- which is exactly the failure mode we report.
    """
    from models.train_eval import safe_auroc

    pid = np.array(["A"] * 4 + ["B"] * 4)
    label = np.array([0, 0, 0, 1, 1, 1, 1, 0])
    scores = np.array([0.40, 0.35, 0.30, 0.10,   # gene A: the pathogenic one ranks last
                       0.60, 0.65, 0.70, 0.95])  # gene B: the benign one ranks first
    d = {"protein_id": pid, "label": label, "tier": np.array(["t"] * 8)}

    pooled = safe_auroc(label, scores)
    per_gene = np.mean(list(per_protein_auroc(d, scores).values()))

    assert pooled > 0.5, pooled
    assert per_gene < 0.5, per_gene
    assert pooled - per_gene > 0.5, "the two averages should disagree sharply here"


def test_paired_p_value_does_not_depend_on_float_noise_from_seed_averaging():
    # Per-gene AUROC sits on a coarse grid, so many genes move by the same step and
    # should tie. Averaging three identical seed fits perturbs the last bit; the
    # p-value must not move with it. Before the fix one arm reported p = 0.0065 in one
    # table and p = 0.0078 in another from exactly this.
    rng = np.random.default_rng(1)
    k = rng.integers(2, 12, 1003)
    base = rng.integers(0, k + 1) / k
    arm = np.clip(base + rng.choice([0, 0, 0, 1, -1, 2, 1], 1003) / k, 0, 1)
    avg3 = lambda x: np.array([np.mean([v, v, v]) for v in x])  # noqa: E731
    assert (avg3(arm) != arm).any(), "fixture must actually perturb some values"
    assert paired_test(arm, base) == paired_test(avg3(arm), avg3(base))


def test_paired_delta_averages_over_unchanged_genes_too():
    arm = np.array([0.6, 0.5, 0.5, 0.5, 0.7, 0.8, 0.9, 0.6])
    base = np.array([0.5, 0.5, 0.5, 0.5, 0.6, 0.7, 0.8, 0.5])
    delta, n_changed, _ = paired_test(arm, base)
    assert n_changed == 5
    assert delta == pytest.approx(0.5 / 8)


def test_pratt_keeps_unchanged_genes_in_the_ranking():
    # The same changed genes, with and without a block of unchanged ones beside them.
    # Pratt ranks the block, so its p-value must respond to it.
    changed_arm = np.array([0.6, 0.7, 0.9, 0.6, 0.8, 0.4, 0.75])
    changed_base = np.full(7, 0.5)
    flat = np.full(40, 0.5)
    arm, base = np.r_[changed_arm, flat], np.r_[changed_base, flat]
    assert pratt_p(arm, base) != pratt_p(changed_arm, changed_base)


def test_pratt_is_undefined_when_nothing_changed():
    assert np.isnan(pratt_p(np.full(10, 0.5), np.full(10, 0.5)))
