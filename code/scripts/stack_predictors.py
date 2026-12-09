"""Does fitting across genes add anything to the best predictors that need no labels?

The study recommends fitting one classifier across all genes rather than one per gene,
and then finds that several published predictors trained without clinical labels rank
variants better than that classifier does. The two findings meet in one question: is
pooling a way to train a classifier from scratch, or a way to use the benchmark's labels
on top of whatever the best unsupervised score already knows?

For each such predictor this fits the study's pooled logistic regression with the
predictor's score added as one more feature, and compares it gene by gene with the
predictor alone. Nothing about the estimator changes, so a gain is what the labels add.

Fairness is kept as in external_predictors.py: the predictor's sign is fixed on the
training split, and both sides are scored on the same variants -- those the predictor
covers in both splits.

Outputs (results/tables/):
    stacked_predictors_<tag>.csv / .md
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import feature_matrix, fit_logreg, load, safe_auroc  # noqa: E402
from scripts.external_predictors import (  # noqa: E402
    CLINICAL_LABELS,
    META,
    external_scores,
    lookup,
    per_gene,
)
from scripts.significance import paired_test  # noqa: E402

TABLES = ROOT / "results" / "tables"


def subset(d: dict, mask: np.ndarray) -> dict:
    return {k: v[mask] for k, v in d.items()}


def quantile_of(reference: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Each value's empirical quantile among the training scores.

    Some published scores have extreme outliers (EVE reaches -584,747 against a median
    near -5), and standardising such a column leaves the bulk of it near one constant,
    so the classifier cannot use it. The quantile is monotone, so the predictor's own
    within-gene ranking, and its AUROC, are untouched; it only puts the column on a
    scale a regularised linear model can weigh.
    """
    ref = np.sort(reference)
    return np.searchsorted(ref, values, side="right") / len(ref)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--model", default="ESM2-150M")
    ap.add_argument("--tag", default="150m")
    ap.add_argument("--min-coverage", type=float, default=0.85,
                    help="skip predictors covering less of either split than this")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    ext = external_scores(set(test["protein_id"]) | set(train["protein_id"]))
    candidates = [c for c in ext.columns if c not in META and c not in CLINICAL_LABELS]

    rows = []
    for col in candidates:
        tr, te = lookup(train, ext, col), lookup(test, ext, col)
        ok_tr, ok_te = ~np.isnan(tr), ~np.isnan(te)
        if ok_tr.mean() < args.min_coverage or ok_te.mean() < args.min_coverage:
            print(f"  {col}: coverage {ok_tr.mean():.2f}/{ok_te.mean():.2f}; skipped",
                  flush=True)
            continue
        sign = -1.0 if safe_auroc(train["label"][ok_tr], tr[ok_tr]) < 0.5 else 1.0
        trn, tst = subset(train, ok_tr), subset(test, ok_te)
        p_tr, p_te = sign * tr[ok_tr], sign * te[ok_te]

        q_tr, q_te = quantile_of(p_tr, p_tr), quantile_of(p_tr, p_te)
        x_tr = np.hstack([feature_matrix(trn, args.kind), q_tr[:, None]])
        x_te = np.hstack([feature_matrix(tst, args.kind), q_te[:, None]])
        stacked = fit_logreg(x_tr, trn["label"], args.seed).predict_proba(x_te)[:, 1]

        everything = np.ones(len(tst["label"]), bool)
        alone = per_gene(tst, p_te, everything)
        both = per_gene(tst, stacked, everything)
        keys = sorted(set(alone) & set(both))
        delta, n_changed, p = paired_test(np.array([both[k] for k in keys]),
                                          np.array([alone[k] for k in keys]))
        rows.append({
            "predictor": col, "n_genes": len(keys),
            "predictor_alone": float(np.mean([alone[k] for k in keys])),
            "pooled_with_predictor": float(np.mean([both[k] for k in keys])),
            "delta": delta, "n_changed": n_changed, "p_value": p,
        })
        print(f"  {col}: alone {rows[-1]['predictor_alone']:.4f}, pooled with it "
              f"{rows[-1]['pooled_with_predictor']:.4f}, {delta:+.4f} (p = {p:.3g})",
              flush=True)

    table = pd.DataFrame(rows).sort_values("predictor_alone", ascending=False)
    table.to_csv(TABLES / f"stacked_predictors_{args.tag}.csv", index=False)
    gains = int(((table.delta > 0) & (table.p_value < 0.05)).sum())
    losses = int(((table.delta < 0) & (table.p_value < 0.05)).sum())
    lines = [
        f"# Pooling on top of predictors that need no labels ({args.model})", "",
        "Each row fits the study's pooled classifier with one published predictor's score "
        "added as a feature, and compares it gene by gene with that predictor alone, on "
        "the variants the predictor covers. `delta` is pooled-with-predictor minus "
        "predictor alone; paired Wilcoxon over genes.", "",
        table.to_markdown(index=False, floatfmt=".4f"), "",
        f"Fitting across genes on top of the predictor helps significantly for {gains} of "
        f"{len(table)} predictors and hurts for {losses} (p < 0.05, uncorrected).",
    ]
    (TABLES / f"stacked_predictors_{args.tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
