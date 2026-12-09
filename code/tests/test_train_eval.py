"""Prove the evaluation plumbing on inputs whose correct answer is known in advance.

No model is involved. Features are constructed so the right result is arithmetic:
a perfectly separating score must yield AUROC 1.0, an inverted one 0.0, and pure noise
must land near 0.5. If the metric or per-tier grouping were wired up wrongly, these
would fail -- which is the only way to know the real numbers mean what they claim.
"""

from __future__ import annotations

import numpy as np
import pytest

from models.train_eval import (
    TIER_ORDER,
    evaluate,
    feature_matrix,
    pathogenicity_score,
    per_protein_scores,
    pooled_scores,
    safe_auprc,
    safe_auroc,
)

DIM = 8


def make_features(n_proteins: int, per_protein: int, separable: bool, seed: int = 0) -> dict:
    """Build a features dict in the same shape esm_features.py writes.

    When `separable`, the embedding and the zero-shot score both carry the label
    cleanly; otherwise they are noise independent of it.
    """
    rng = np.random.default_rng(seed)
    protein_id, mutant, label, tier = [], [], [], []
    for p in range(n_proteins):
        for i in range(per_protein):
            protein_id.append(f"NP_{p:06d}.1")
            mutant.append(f"A{i + 1}G")
            label.append(i % 2)
            tier.append(TIER_ORDER[p % len(TIER_ORDER)])

    label = np.array(label)
    if separable:
        zero_shot = np.where(label == 1, 2.0, -2.0) + rng.normal(0, 0.01, len(label))
        emb = rng.normal(0, 0.01, (len(label), DIM)) + label[:, None]
    else:
        zero_shot = rng.normal(0, 1.0, len(label))
        emb = rng.normal(0, 1.0, (len(label), DIM))

    return {
        "protein_id": np.array(protein_id),
        "mutant": np.array(mutant),
        "label": label,
        "tier": np.array(tier),
        "zero_shot": zero_shot.astype(np.float32),
        "emb_mut": emb.astype(np.float32),
        "emb_wt": np.zeros((len(label), DIM), dtype=np.float32),
        "emb_pos": emb.astype(np.float32),
        "emb_delta": emb.astype(np.float32),
    }


# --- metric helpers ----------------------------------------------------------------

def test_perfect_score_gives_auroc_one():
    y = np.array([0, 0, 1, 1])
    assert safe_auroc(y, np.array([0.1, 0.2, 0.8, 0.9])) == 1.0


def test_inverted_score_gives_auroc_zero():
    y = np.array([0, 0, 1, 1])
    assert safe_auroc(y, np.array([0.9, 0.8, 0.2, 0.1])) == 0.0


def test_single_class_returns_nan_rather_than_crashing():
    """Tiny proteins routinely have one class in the test split; that must not abort
    a whole evaluation run."""
    y = np.array([1, 1, 1])
    assert np.isnan(safe_auroc(y, np.array([0.1, 0.5, 0.9])))
    assert np.isnan(safe_auprc(y, np.array([0.1, 0.5, 0.9])))


# --- feature assembly --------------------------------------------------------------

def test_combo_features_concatenate_all_three_sources():
    d = make_features(2, 4, separable=True)
    combo = feature_matrix(d, "combo")
    assert combo.shape == (len(d["label"]), DIM * 2 + 1)
    np.testing.assert_allclose(combo[:, -1], d["zero_shot"])


def test_unknown_feature_kind_is_rejected():
    with pytest.raises(ValueError):
        feature_matrix(make_features(1, 4, separable=True), "not_a_kind")


# --- evaluation --------------------------------------------------------------------

def test_evaluate_reports_every_populated_tier_plus_totals():
    test = make_features(len(TIER_ORDER), 4, separable=True)
    rows = evaluate(test, test["zero_shot"], "m")
    tiers = {r["tier"] for r in rows}
    assert tiers == set(TIER_ORDER) | {"all", "macro_per_protein"}
    assert all(r["method"] == "m" for r in rows)


def test_evaluate_counts_add_up():
    test = make_features(len(TIER_ORDER), 6, separable=True)
    rows = evaluate(test, test["zero_shot"], "m")
    by_tier = {r["tier"]: r["n"] for r in rows}
    assert sum(by_tier[t] for t in TIER_ORDER) == by_tier["all"] == len(test["label"])


def test_separable_zero_shot_scores_perfectly_in_every_tier():
    test = make_features(len(TIER_ORDER), 6, separable=True)
    for row in evaluate(test, test["zero_shot"], "zero_shot"):
        assert row["auroc"] == pytest.approx(1.0), f"tier {row['tier']} not perfect"


def test_noise_scores_near_chance():
    test = make_features(8, 40, separable=False, seed=1)
    overall = next(r for r in evaluate(test, test["zero_shot"], "noise") if r["tier"] == "all")
    assert 0.35 < overall["auroc"] < 0.65, f"noise gave AUROC {overall['auroc']:.3f}"


# --- trained models ----------------------------------------------------------------

def test_pooled_model_learns_a_separable_signal():
    train = make_features(6, 20, separable=True, seed=0)
    test = make_features(6, 20, separable=True, seed=1)
    scores = pooled_scores(train, test, "mut", seed=0)
    assert safe_auroc(test["label"], scores) > 0.95


def test_per_protein_model_learns_a_separable_signal():
    train = make_features(6, 20, separable=True, seed=0)
    test = make_features(6, 20, separable=True, seed=1)
    scores = per_protein_scores(train, test, "mut", seed=0)
    assert not np.isnan(scores).any(), "some test variants were never scored"
    assert safe_auroc(test["label"], scores) > 0.95


def test_per_protein_falls_back_to_zero_shot_when_a_protein_is_untrainable():
    """A protein whose training rows are all one class cannot fit a classifier. The
    code must fall back to the zero-shot score rather than emit NaN or crash."""
    train = make_features(2, 20, separable=True, seed=0)
    test = make_features(2, 20, separable=True, seed=1)

    # Force the first protein's training labels to a single class.
    first = train["protein_id"] == train["protein_id"][0]
    train["label"] = train["label"].copy()
    train["label"][first] = 1

    scores = per_protein_scores(train, test, "mut", seed=0)
    affected = test["protein_id"] == test["protein_id"][0]
    np.testing.assert_allclose(scores[affected], pathogenicity_score(test)[affected])
    assert not np.isnan(scores).any()


# --- augmentation plumbing ---------------------------------------------------------

def test_concat_features_stacks_every_array():
    from models.train_eval import concat_features

    a = make_features(2, 4, separable=True, seed=0)
    b = make_features(2, 4, separable=True, seed=1)
    merged = concat_features([a, b])

    assert set(merged) == set(a)
    for key in a:
        assert len(merged[key]) == len(a[key]) + len(b[key])
    np.testing.assert_array_equal(merged["label"][: len(a["label"])], a["label"])


def test_concat_features_rejects_mismatched_keys():
    """Silently dropping a key would misalign features against labels."""
    from models.train_eval import concat_features

    a = make_features(1, 4, separable=True)
    b = make_features(1, 4, separable=True)
    del b["emb_wt"]
    with pytest.raises(ValueError):
        concat_features([a, b])


# --- zero-shot sign convention -----------------------------------------------------

def test_pathogenicity_score_negates_the_wild_type_marginal():
    """ESM2's wild-type-marginal score is log p(mut) - log p(wt): a disruptive
    substitution scores *negative*. Every metric assumes higher = pathogenic, so the
    score must be flipped. Getting this wrong yields AUROC < 0.5, which reads as
    "no signal" rather than "inverted" -- it does not crash and it is easy to miss."""
    from models.train_eval import pathogenicity_score

    d = {"zero_shot": np.array([-3.0, 0.0, 2.0])}
    np.testing.assert_allclose(pathogenicity_score(d), [3.0, -0.0, -2.0])


def test_zero_shot_arm_beats_chance_on_realistic_signs():
    """Build data with the real physical convention -- pathogenic variants get more
    negative wild-type-marginal scores -- and confirm the reported AUROC is above 0.5.
    Before the sign fix this produced ~0.36 on real ESM2 features."""
    from models.train_eval import pathogenicity_score

    test = make_features(len(TIER_ORDER), 8, separable=True)
    # Pathogenic (label 1) must score LOW under the natural convention.
    test["zero_shot"] = np.where(test["label"] == 1, -2.0, 2.0).astype(np.float32)

    rows = evaluate(test, pathogenicity_score(test), "zero_shot")
    overall = next(r for r in rows if r["tier"] == "all")
    assert overall["auroc"] == pytest.approx(1.0), (
        f"zero-shot arm gave AUROC {overall['auroc']:.3f}; sign convention is wrong"
    )


def test_scores_within_rounding_noise_are_a_tie_not_a_ranking():
    # Two held-out variants, one of each class, whose scores differ only in the last
    # bits. Which is larger depends on the platform the classifier ran on; the AUROC
    # must not. Before the fix this gene scored 0 or 1 depending on the machine.
    y = np.array([1, 0])
    above = safe_auroc(y, np.array([0.5 + 1e-13, 0.5]))
    below = safe_auroc(y, np.array([0.5 - 1e-13, 0.5]))
    assert above == below == 0.5


def test_rounding_does_not_merge_scores_that_really_differ():
    y = np.array([1, 0, 1, 0])
    assert safe_auroc(y, np.array([0.9, 0.1, 0.8, 0.2])) == 1.0
    assert safe_auroc(y, np.array([0.5 + 1e-6, 0.5, 0.6, 0.4])) == 1.0
