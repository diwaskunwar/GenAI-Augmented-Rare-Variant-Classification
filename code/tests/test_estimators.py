"""Pin the estimator comparison on data whose answer is arranged in advance.

The claim this supports -- that one classifier across all genes beats one per gene -- is
the paper's only positive recommendation, so the machinery behind it should fail loudly
rather than quietly. Two things are checked: that the paired test counts wins, ties and
losses the way the report describes, and that a gene-level bootstrap widens as the number
of genes shrinks, which is the property that makes resampling genes rather than variants
the honest choice.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.pooled_vs_pergene import bootstrap_mean_ci, paired, per_gene_auroc  # noqa: E402


def make_test(n_genes: int, per_gene: int) -> dict:
    pids = np.repeat([f"P{i}" for i in range(n_genes)], per_gene)
    labels = np.tile([0, 1] * (per_gene // 2 + 1), n_genes)[: len(pids)]
    return {"protein_id": pids, "label": labels,
            "tier": np.array(["ultra_sparse"] * len(pids))}


class TestPerGeneAuroc:
    def test_perfect_scores_give_one_per_gene(self):
        test = make_test(4, 4)
        scores = test["label"].astype(float)
        assert set(per_gene_auroc(test, scores).values()) == {1.0}

    def test_inverted_scores_give_zero_per_gene(self):
        test = make_test(4, 4)
        assert set(per_gene_auroc(test, -test["label"].astype(float)).values()) == {0.0}

    def test_single_class_genes_are_excluded_not_imputed(self):
        # A gene whose held-out variants are all benign has no defined AUROC. Filling in
        # 0.5 would drag every average toward chance and look like a real measurement.
        test = {"protein_id": np.array(["P1"] * 4 + ["P2"] * 4),
                "label": np.array([0, 1, 0, 1] + [0, 0, 0, 0]),
                "tier": np.array(["sparse"] * 8)}
        out = per_gene_auroc(test, np.arange(8, dtype=float))
        assert list(out) == ["P1"]


class TestPaired:
    def test_counts_wins_ties_and_losses(self):
        a = {"g1": 0.9, "g2": 0.5, "g3": 0.2}
        b = {"g1": 0.4, "g2": 0.5, "g3": 0.6}
        delta, _, wins, ties, losses = paired(a, b)
        assert (wins, ties, losses) == (1, 1, 1)
        np.testing.assert_allclose(delta, ((0.5) + 0.0 + (-0.4)) / 3)

    def test_only_shared_genes_are_compared(self):
        # An arm that scores a gene the baseline could not score must not contribute a
        # one-sided difference to the mean.
        a = {"g1": 0.9, "g2": 0.8, "gX": 1.0}
        b = {"g1": 0.4, "g2": 0.3}
        delta, _, wins, ties, losses = paired(a, b)
        assert wins + ties + losses == 2
        np.testing.assert_allclose(delta, 0.5)

    def test_p_value_is_absent_when_too_few_genes_differ(self):
        a = {f"g{i}": 0.5 for i in range(10)}
        b = dict(a)
        a["g0"] = 0.9
        assert np.isnan(paired(a, b)[1])

    def test_a_consistent_advantage_is_detected(self):
        a = {f"g{i}": 0.6 + i * 0.01 for i in range(20)}
        b = {f"g{i}": 0.4 + i * 0.01 for i in range(20)}
        delta, p, wins, ties, losses = paired(a, b)
        assert delta > 0 and p < 0.01
        assert (wins, ties, losses) == (20, 0, 0)


class TestBootstrap:
    def test_interval_brackets_the_mean(self):
        rng = np.random.default_rng(0)
        values = rng.normal(0.2, 0.1, size=200)
        lo, hi = bootstrap_mean_ci(values, 2000, rng)
        assert lo < values.mean() < hi

    def test_fewer_genes_give_a_wider_interval(self):
        # The whole reason for resampling genes is that there are few of them. If the
        # interval did not widen as they thinned out, it would not be measuring that.
        rng = np.random.default_rng(1)
        pool = rng.normal(0.15, 0.2, size=400)
        wide = bootstrap_mean_ci(pool[:20], 4000, rng)
        narrow = bootstrap_mean_ci(pool, 4000, rng)
        assert (wide[1] - wide[0]) > (narrow[1] - narrow[0])

    def test_too_few_values_return_nan_rather_than_a_number(self):
        rng = np.random.default_rng(0)
        assert all(np.isnan(v) for v in bootstrap_mean_ci(np.array([0.1, 0.2]), 100, rng))
