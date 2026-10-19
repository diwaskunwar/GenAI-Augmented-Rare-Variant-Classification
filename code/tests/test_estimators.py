"""Pin the estimator comparison on data whose answer is arranged in advance.

The claim this supports -- that one classifier across all genes beats one per gene -- is
the paper's only positive recommendation, so the machinery behind it should fail loudly
rather than quietly. Two things are checked: that the paired test counts wins, ties and
losses the way the report describes, and that a gene-level bootstrap widens as the number
of genes shrinks, which is the property that makes resampling genes rather than variants
the honest choice.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import safe_auroc  # noqa: E402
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
                "label": np.array([0, 1, 0, 1, 0, 0, 0, 0]),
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


class TestColdStart:
    """The cold-start estimator must never see the gene it is scoring.

    This is the one property the whole cold-start claim rests on, and a subtle indexing
    slip would leave the gene's own variants in the fit while everything still ran and
    produced plausible numbers. The test makes the leak visible: the target gene's
    labelling is inverted relative to every other gene, so a model that peeked at it would
    score well and a model that did not must score badly.
    """

    def build(self, n_other_genes: int = 12, per_gene: int = 8, dim: int = 3) -> tuple:
        rng = np.random.default_rng(0)

        def rows(pid, invert):
            labels = np.array([0, 1] * (per_gene // 2))
            x = rng.normal(size=(len(labels), dim))
            # Feature 0 carries the signal; its sign is flipped for the inverted gene.
            x[:, 0] = (labels * (-1.0 if invert else 1.0)
                       + rng.normal(0, 0.01, len(labels)))
            return pid, labels, x

        pids, labels, feats = [], [], []
        for pid, invert in [("TARGET", True)] + [
            (f"P{i}", False) for i in range(n_other_genes)
        ]:
            p, y, x = rows(pid, invert)
            pids += [p] * len(y)
            labels.append(y)
            feats.append(x)
        labels = np.concatenate(labels)
        feats = np.vstack(feats)
        n = len(labels)
        data = {
            "protein_id": np.array(pids), "label": labels,
            "mutant": np.array([f"A{i}G" for i in range(n)]),
            "tier": np.array(["sparse"] * n),
            "zero_shot": np.zeros(n, dtype=np.float32),
            "emb_mut": feats.astype(np.float32),
            "emb_wt": feats.astype(np.float32),
            "emb_pos": feats.astype(np.float32),
            "emb_delta": feats.astype(np.float32),
        }
        return data, data

    def test_the_target_gene_contributes_no_labels(self):
        from scripts.pooled_vs_pergene import leave_one_gene_out_scores

        train, test = self.build()
        scores = leave_one_gene_out_scores(train, test, "mut", 0, ["TARGET"])
        m = test["protein_id"] == "TARGET"
        auroc = safe_auroc(test["label"][m], scores[m])
        # Every other gene says "high feature 0 means pathogenic"; TARGET is the reverse.
        # A model fitted without TARGET must therefore get TARGET backwards.
        assert auroc < 0.25, f"cold-start model scored {auroc:.3f}; it saw the target gene"

    def test_genes_not_requested_are_left_unscored(self):
        from scripts.pooled_vs_pergene import leave_one_gene_out_scores

        train, test = self.build()
        scores = leave_one_gene_out_scores(train, test, "mut", 0, ["TARGET"])
        assert np.isfinite(scores[test["protein_id"] == "TARGET"]).all()
        assert np.isnan(scores[test["protein_id"] == "P0"]).all()

    def test_unscored_genes_are_excluded_from_the_average(self):
        from scripts.pooled_vs_pergene import leave_one_gene_out_scores

        train, test = self.build()
        scores = leave_one_gene_out_scores(train, test, "mut", 0, ["TARGET"])
        # Scoring a gene as chance rather than omitting it would drag every average this
        # estimator appears in toward 0.5 without anyone noticing.
        assert list(per_gene_auroc(test, scores)) == ["TARGET"]


class TestGainVsSize:
    """The scarcity-gradient test must be able to find a gradient when one is there.

    A null result is only worth reporting if the procedure that produced it could have
    produced the alternative. These run the script over data built with a gradient and
    over data built without one, and require it to tell them apart.
    """

    def workspace(self, tmp_path, gradient: bool):
        rng = np.random.default_rng(0)
        n = 200
        sizes = rng.integers(2, 21, n)
        # With a gradient, the gain shrinks as the training set grows; without, it does not.
        gain = (0.4 - 0.015 * sizes if gradient else np.full(n, 0.2))
        gain = gain + rng.normal(0, 0.02, n)
        pids = [f"P{i}" for i in range(n)]

        pd.DataFrame({
            "protein_id": pids, "tier": ["sparse"] * n, "n_test": 5,
            "per-gene": 0.5, "pooled across genes": 0.5 + gain,
            "zero-shot (untrained)": 0.6,
        }).to_csv(tmp_path / "est.csv", index=False)

        pd.DataFrame({
            "protein_id": np.repeat(pids, sizes),
        }).to_parquet(tmp_path / "train.parquet", index=False)
        return tmp_path

    def run(self, ws, tag):
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "gain_vs_size.py"),
             "--estimators", str(ws / "est.csv"), "--train", str(ws / "train.parquet"),
             "--tag", tag],
            capture_output=True, text=True, check=False, cwd=ROOT)
        assert result.returncode == 0, result.stderr
        return (ROOT / "results" / "tables" / f"{tag}.md").read_text()

    def test_a_real_gradient_is_detected(self, tmp_path):
        report = self.run(self.workspace(tmp_path, gradient=True), "test_gradient")
        assert "The gain falls as a gene's training set grows" in report

    def test_a_flat_gain_is_reported_as_flat(self, tmp_path):
        report = self.run(self.workspace(tmp_path, gradient=False), "test_flat")
        assert "The gain is flat across gene size" in report

    def test_genes_without_a_training_size_are_dropped(self, tmp_path):
        ws = self.workspace(tmp_path, gradient=False)
        est = pd.read_csv(ws / "est.csv")
        est.loc[len(est)] = ["GHOST", "sparse", 5, 0.5, 0.9, 0.6]
        est.to_csv(ws / "est.csv", index=False)
        report = self.run(ws, "test_ghost")
        # The inner join keeps the 200 genes present in both, not the 201 in the CSV.
        assert "200 genes" in report
