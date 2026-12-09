"""Pin the helpers behind the later analyses on inputs whose answer is known."""

from __future__ import annotations

import numpy as np
import pandas as pd

from scripts.filter_from_features import rebuild
from scripts.stack_predictors import quantile_of


def test_rebuild_applies_both_filters_and_nothing_else():
    real = {"protein_id": np.array(["P1", "P1", "P2", "P2"]),
            "zero_shot": np.array([-3.0, 1.0, -1.0, 0.5])}
    syn = {"protein_id": np.array(["P1", "P1", "P1", "P2"]),
           # W->P scores -4 under BLOSUM62 and is dropped; A->S scores +1 and is kept.
           "mutant": np.array(["W10P", "A11S", "A12S", "A13S"]),
           # The third falls outside P1's real range [-3, 1] and is dropped.
           "zero_shot": np.array([0.0, 0.0, 2.0, 0.0]),
           "label": np.array([1, 0, 1, 0])}
    kept = rebuild(syn, real)
    assert list(kept["mutant"]) == ["A11S", "A13S"]
    assert list(kept["label"]) == [0, 0]


def test_quantile_keeps_order_and_tames_outliers():
    train = np.array([-584747.2, -8.0, -5.5, -2.0, 12.0])
    test = np.array([-600000.0, -6.0, -3.0, 20.0])
    q = quantile_of(train, test)
    assert np.all(np.diff(q) > 0), "monotone, so within-gene rankings are unchanged"
    assert q.min() >= 0 and q.max() <= 1
    assert quantile_of(train, train)[1] - quantile_of(train, train)[0] == 0.2


def test_filtering_census_counts_pairs_by_direction(tmp_path, monkeypatch):
    import scripts.filtering_pairs as fp

    rows = []
    for arm, tier, d in [("neighbour_1x_unfiltered", "all", 0.04),
                         ("neighbour_1x_filtered", "all", 0.01),
                         ("threshold_1x_unfiltered", "all", -0.02),
                         ("threshold_1x_filtered", "all", -0.03)]:
        rows.append({"arm": arm, "tier": tier, "paired_delta": d})
    pd.DataFrame(rows).to_csv(tmp_path / "one.csv", index=False)
    monkeypatch.setattr(fp, "TABLES", tmp_path)
    monkeypatch.setattr(fp, "SOURCES", {"X": "one.csv"})
    t = fp.pairs()
    assert len(t) == 2
    helped = t[t.unfiltered > 0].iloc[0]
    assert helped.filtered < helped.unfiltered
    hurt = t[t.unfiltered < 0].iloc[0]
    assert hurt.filtered < hurt.unfiltered
