"""Does the per-gene failure survive a change of classifier?

Every number in this study comes from one estimator: regularised logistic regression. The
central negative result --- that fitting per gene is worse than fitting across genes, and
that augmenting a per-gene fit does not rescue it --- would be much weaker if it turned out
to be a property of that one choice rather than of the data.

So the same comparison is run under four families with different inductive biases:

``logreg``
    The study's estimator. Linear, heavily regularised, L2.
``hist_gb``
    Gradient-boosted trees. Non-linear, handles interactions, no scaling needed.
``random_forest``
    Bagged trees. High variance individually, averaged; a different bias again.
``mlp``
    A small neural network. Non-linear and smooth rather than piecewise constant.

Each is asked the same two questions on the same features and the same splits: fitted per
gene, and fitted once across all genes, both evaluated as AUROC within each gene and
averaged over genes. If the per-gene estimator loses under all four, the finding belongs to
the regime --- a dozen labels in a thousand-dimensional space --- and not to logistic
regression.

The comparison is deliberately *not* a search for the best classifier. No hyperparameter is
tuned on the test set, each family keeps defaults suited to small samples, and the point is
the direction of the gap rather than its exact size.

Outputs (results/tables/):
    classifier_families.csv  -- per-family macro per-gene AUROC under both estimators
    classifier_families.md   -- the paired tests and what they imply
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_backend
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    feature_matrix,
    load,
    pathogenicity_score,
    safe_auroc,
)
from scripts.significance import paired_test  # noqa: E402

TABLES = ROOT / "results" / "tables"


def build(family: str, seed: int):
    """One estimator per family, configured for roughly ten training examples.

    These are not tuned. Each is the standard small-sample configuration for its family:
    strong regularisation where the family has a knob for it, shallow trees where depth
    would otherwise memorise, and a single small hidden layer rather than a deep stack.
    Tuning any of them against the test set would answer a different and easier question.
    """
    if family == "logreg":
        return make_pipeline(
            StandardScaler(),
            LogisticRegression(C=0.01, max_iter=2000, class_weight="balanced",
                               random_state=seed))
    if family == "hist_gb":
        # Trees need no scaling. Depth and leaf count are held down hard because the
        # per-gene fits see about ten rows.
        return HistGradientBoostingClassifier(
            max_depth=3, max_leaf_nodes=4, max_iter=100, learning_rate=0.1,
            min_samples_leaf=2, l2_regularization=1.0, random_state=seed)
    if family == "random_forest":
        return RandomForestClassifier(
            n_estimators=300, max_depth=4, min_samples_leaf=2,
            class_weight="balanced", n_jobs=1, random_state=seed)
    if family == "mlp":
        return make_pipeline(
            StandardScaler(),
            MLPClassifier(hidden_layer_sizes=(32,), alpha=1.0, max_iter=1000,
                          early_stopping=False, random_state=seed))
    raise SystemExit(f"unknown family {family!r}")


FAMILIES = ["logreg", "hist_gb", "random_forest", "mlp"]


def fit_quietly(model, x: np.ndarray, y: np.ndarray):
    """Fit, tolerating the convergence warnings small samples provoke.

    An MLP on ten rows will not converge and says so loudly. That is expected here and is
    part of what the comparison is measuring, so the warning is suppressed rather than
    allowed to bury the output. A genuine failure still raises.
    """
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return model.fit(x, y)


def per_gene_scores(train: dict, test: dict, xtr: np.ndarray, xte: np.ndarray,
                    family: str, seed: int) -> np.ndarray:
    """Score each gene with a model fitted on that gene alone.

    Genes with fewer than two usable training variants have no model under any family, so
    they fall back to the untrained zero-shot score exactly as in ``train_eval.py``. Using
    a different fallback here would make the families incomparable to the rest of the
    paper.
    """
    scores = np.full(len(test["label"]), np.nan, dtype=float)
    fallback = pathogenicity_score(test)
    for pid in np.unique(test["protein_id"]):
        tr = train["protein_id"] == pid
        te = test["protein_id"] == pid
        ytr = train["label"][tr]
        if tr.sum() < 2 or len(np.unique(ytr)) < 2:
            scores[te] = fallback[te]
            continue
        model = fit_quietly(build(family, seed), xtr[tr], ytr)
        scores[te] = model.predict_proba(xte[te])[:, 1]
    return scores


def pooled_scores(train: dict, xtr: np.ndarray, xte: np.ndarray,
                  family: str, seed: int) -> np.ndarray:
    """One classifier over every gene's training variants, applied to all test variants."""
    model = fit_quietly(build(family, seed), xtr, train["label"])
    return model.predict_proba(xte)[:, 1]


def per_gene_auroc(test: dict, scores: np.ndarray) -> dict[str, float]:
    out = {}
    for pid in np.unique(test["protein_id"]):
        m = test["protein_id"] == pid
        if not np.isfinite(scores[m]).all():
            continue
        a = safe_auroc(test["label"][m], scores[m])
        if not np.isnan(a):
            out[pid] = a
    return out


def paired(a: dict[str, float], b: dict[str, float]) -> tuple[float, float, int, int, int]:
    """Mean paired difference a - b over the genes both estimators scored."""
    keys = [k for k in a if k in b]
    if len(keys) < 6:
        return (np.nan, np.nan, 0, 0, 0)
    x = np.array([a[k] for k in keys])
    y = np.array([b[k] for k in keys])
    # Rounded as paired_test rounds, so a gene counted as tied is one the test drops.
    diff = np.round(x - y, 10)
    better = int((diff > 0).sum())
    worse = int((diff < 0).sum())
    tied = int((diff == 0).sum())
    delta, _, p = paired_test(x, y)
    return (delta, p, better, tied, worse)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--families", nargs="+", default=FAMILIES)
    ap.add_argument("--jobs", type=int, default=-1)
    ap.add_argument("--model", default="", help="model name for the report header")
    ap.add_argument("--tag", default="classifier_families")
    ap.add_argument("--min-test-variants", type=int, default=0, metavar="K",
                    help="restrict every comparison to genes with at least K held-out "
                         "variants, as pooled_vs_pergene.py does. Per-gene AUROC is "
                         "degenerate below about four held-out variants, and the "
                         "manuscript currently withdraws the pooled-beats-zero-shot "
                         "claim on that ground; this is how to find out whether the "
                         "claim survives on the genes that can actually be measured")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)

    if args.min_test_variants:
        # Same rule and same wording as pooled_vs_pergene.py, deliberately: if the two
        # scripts restricted the evaluation set differently their numbers could not be
        # read side by side. Only the test set narrows; training data is untouched.
        sizes = pd.Series(test["protein_id"]).value_counts()
        keep = set(sizes[sizes >= args.min_test_variants].index)
        mask = np.array([p in keep for p in test["protein_id"]])
        print(f"min-test-variants={args.min_test_variants}: keeping {len(keep):,} of "
              f"{len(sizes):,} genes ({mask.sum():,} of {len(mask):,} test variants)",
              flush=True)
        test = {k: v[mask] for k, v in test.items()}

    xtr, xte = feature_matrix(train, args.kind), feature_matrix(test, args.kind)
    print(f"train {len(train['label']):,} | test {len(test['label']):,} | "
          f"features {xtr.shape[1]}", flush=True)

    zero_shot = pathogenicity_score(test)
    zs_per_gene = per_gene_auroc(test, zero_shot)

    def run(family: str) -> dict:
        started = time.time()
        pg = per_gene_auroc(test, per_gene_scores(train, test, xtr, xte, family, args.seed))
        pl = per_gene_auroc(test, pooled_scores(train, xtr, xte, family, args.seed))
        delta, p, better, tied, worse = paired(pl, pg)
        zs_delta, zs_p, *_ = paired(pl, zs_per_gene)
        return {
            "family": family,
            "per_gene": float(np.mean(list(pg.values()))) if pg else np.nan,
            "pooled": float(np.mean(list(pl.values()))) if pl else np.nan,
            "pooled_minus_per_gene": delta,
            "p_value": p,
            "genes_better": better, "genes_tied": tied, "genes_worse": worse,
            "pooled_minus_zero_shot": zs_delta,
            "p_vs_zero_shot": zs_p,
            "seconds": round(time.time() - started, 1),
        }

    # The families are independent of one another, and the slow ones (the forest, the
    # network) dominate the wall clock, so they run side by side. Inner threading is
    # pinned off for the same reason as in pooled_vs_pergene.py: each fit already
    # saturates a core through BLAS.
    with parallel_backend("loky", inner_max_num_threads=1):
        rows = Parallel(n_jobs=args.jobs)(delayed(run)(f) for f in args.families)

    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"{args.tag}.csv", index=False)

    zs_macro = float(np.mean(list(zs_per_gene.values()))) if zs_per_gene else float("nan")
    header = f" ({args.model})" if args.model else ""
    restriction = (f", restricted to genes with at least {args.min_test_variants} "
                   f"held-out variants" if args.min_test_variants else "")
    lines = [
        f"# Does the per-gene result depend on the classifier?{header}",
        "",
        f"{len(np.unique(test['protein_id'])):,} genes, {len(test['label']):,} test "
        f"variants{restriction}. Every column is macro-averaged AUROC within genes, so "
        f"the families differ only in how the classifier is fitted.",
        "",
        f"The untrained zero-shot score reaches **{zs_macro:.4f}** on the same genes and "
        "is the line every trained estimator has to clear.",
        "",
        table.to_markdown(index=False, floatfmt=".4f"),
        "",
        "## Reading this",
        "",
        "`pooled_minus_per_gene` is the mean paired difference over genes, with a Wilcoxon "
        "signed-rank test. A positive value means fitting one classifier across all genes "
        "beats fitting one per gene, measured gene by gene.",
        "",
    ]

    consistent = table.dropna(subset=["pooled_minus_per_gene"])
    if len(consistent):
        signs = set(np.sign(consistent["pooled_minus_per_gene"]))
        if signs == {1.0}:
            lines += [
                "**Every family points the same way.** The per-gene estimator loses to the "
                "pooled one under a linear model, two tree ensembles and a neural network. "
                "The result is therefore a property of the regime -- roughly a dozen labels "
                "in a space of hundreds of dimensions -- and not of logistic regression.",
                "",
            ]
        else:
            lines += [
                "**The families disagree.** At least one reverses the direction reported in "
                "the manuscript, so the per-gene result is not independent of the "
                "classifier and the manuscript must say so.",
                "",
            ]

    beats_zs = consistent[consistent["pooled_minus_zero_shot"] > 0]
    lines += [
        f"{len(beats_zs)} of {len(consistent)} families beat the untrained score when "
        "pooled. That is the weaker and more important comparison: a trained model that "
        "cannot clear the zero-shot line is not earning its labels.",
        "",
    ]

    (TABLES / f"{args.tag}.md").write_text("\n".join(lines))
    print(table.to_string(index=False))
    print(f"\nwrote -> {TABLES / args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
