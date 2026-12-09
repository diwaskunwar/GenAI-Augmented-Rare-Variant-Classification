"""Train and evaluate variant classifiers, reporting metrics per sparsity tier.

Baselines, in increasing order of what they assume:

``zero_shot``      ESM2 wild-type-marginal log-odds, no training at all. The reference
                   point every trained model has to beat to justify itself.
``logreg_mut``     logistic regression on the mean-pooled mutant embedding
``logreg_delta``   logistic regression on the mutant-minus-wild-type residue embedding
``logreg_combo``   both of the above concatenated with the zero-shot score

Models are trained **per protein**, because that is the clinical setting: a lab has a
handful of classified variants in one gene and wants the next one triaged. A single
global model trained across all proteins is also reported (``pooled``) as an upper
reference -- it sees far more data than the rare-gene setting ever would.

Metrics are always broken out by sparsity tier (``ultra_sparse`` / ``sparse`` /
``moderate`` / ``rich``), since the whole research question is whether augmentation
helps specifically where labels are scarce.

Usage
-----
    uv run python models/train_eval.py \\
        --train data/interim/features_train.npz \\
        --test  data/interim/features_test.npz \\
        --tag baseline
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

TIER_ORDER = ["ultra_sparse", "sparse", "moderate", "rich"]


def load(path: Path) -> dict[str, np.ndarray]:
    with np.load(path, allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def concat_features(parts: list[dict[str, np.ndarray]]) -> dict[str, np.ndarray]:
    """Stack several feature dicts into one training set.

    Used to append synthetic variants to the real ones. Every part must carry the same
    keys, or the arrays would silently misalign.
    """
    keys = set(parts[0])
    for i, part in enumerate(parts[1:], start=1):
        if set(part) != keys:
            raise ValueError(
                f"feature set {i} has keys {sorted(set(part) ^ keys)} that the first does not"
            )
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def pathogenicity_score(d: dict[str, np.ndarray]) -> np.ndarray:
    """Turn the ESM2 wild-type-marginal score into a pathogenicity score.

    ``zero_shot`` is stored with its natural physical sign,
    ``log p(mutant | x_wt) - log p(wild type | x_wt)``: a substitution the model
    considers unlikely scores *negative*, and unlikely substitutions are the disruptive
    ones. Every metric here assumes a higher score means label 1 (pathogenic), so the
    score must be negated before it is used as a classifier output.

    Getting this backwards does not crash and does not look obviously wrong -- it just
    reports an AUROC below 0.5 that reads as "the model has no signal" rather than
    "the sign is flipped". It is kept in one function so there is exactly one place for
    the convention to live.
    """
    return -d["zero_shot"]


def feature_matrix(d: dict[str, np.ndarray], kind: str) -> np.ndarray:
    if kind == "mut":
        return d["emb_mut"]
    if kind == "delta":
        return d["emb_delta"]
    if kind == "combo":
        return np.hstack([d["emb_mut"], d["emb_delta"], d["zero_shot"][:, None]])
    raise ValueError(f"unknown feature kind {kind!r}")


# Scores closer than this are a tie. Per-gene AUROC on a gene with two held-out variants
# is 0, 0.5 or 1, so it turns entirely on which of two scores is larger. A handful of
# genes have a pathogenic and a benign score within 1e-12 of each other, and which one
# wins there depends on the floating-point path through the fit: the same arm gave
# per-gene deltas 0.002 apart on two Kaggle runs and an M1. A difference that small says
# nothing about the variants, so it is scored as the tie it is.
SCORE_DECIMALS = 9


def safe_auroc(y: np.ndarray, s: np.ndarray) -> float:
    """AUROC is undefined for a single-class set -- common for tiny proteins.

    Scores are rounded to ``SCORE_DECIMALS`` first, so the result does not depend on
    the platform the classifier was fitted on.
    """
    if len(np.unique(y)) != 2:
        return np.nan
    return roc_auc_score(y, np.round(np.asarray(s, float), SCORE_DECIMALS))


def safe_auprc(y: np.ndarray, s: np.ndarray) -> float:
    if len(np.unique(y)) != 2:
        return np.nan
    return average_precision_score(y, np.round(np.asarray(s, float), SCORE_DECIMALS))


def fit_logreg(x: np.ndarray, y: np.ndarray, seed: int):
    """Regularised logistic regression. C is small on purpose: with ~10 training
    examples and a 1280-d embedding, anything weaker overfits outright."""
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(C=0.01, max_iter=2000, class_weight="balanced", random_state=seed),
    ).fit(x, y)


def per_protein_scores_detailed(
    train: dict, test: dict, kind: str, seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Score every test variant with a model trained only on its own protein.

    Returns ``(scores, fitted)``, where ``fitted[i]`` says whether variant *i* was
    scored by a classifier or by the untrained zero-shot fallback. The distinction
    matters when deploying: a protein with fewer than two usable training variants has
    no model at all, so its score owes nothing to the training data -- and augmentation
    cannot change it except by making the protein trainable in the first place. Reporting
    a single pooled number hides that whole mechanism.
    """
    scores = np.full(len(test["label"]), np.nan, dtype=float)
    fitted = np.zeros(len(test["label"]), dtype=bool)
    xtr_all, xte_all = feature_matrix(train, kind), feature_matrix(test, kind)

    for pid in np.unique(test["protein_id"]):
        tr = train["protein_id"] == pid
        te = test["protein_id"] == pid
        ytr = train["label"][tr]
        if tr.sum() < 2 or len(np.unique(ytr)) < 2:
            # Not enough of this protein to fit anything; fall back to zero-shot,
            # which needs no training. This is itself a finding worth reporting.
            scores[te] = pathogenicity_score(test)[te]
            continue
        model = fit_logreg(xtr_all[tr], ytr, seed)
        scores[te] = model.predict_proba(xte_all[te])[:, 1]
        fitted[te] = True
    return scores, fitted


def per_protein_scores(train: dict, test: dict, kind: str, seed: int) -> np.ndarray:
    """Scores only; see :func:`per_protein_scores_detailed` for the provenance mask."""
    return per_protein_scores_detailed(train, test, kind, seed)[0]


def pooled_scores(train: dict, test: dict, kind: str, seed: int) -> np.ndarray:
    model = fit_logreg(feature_matrix(train, kind), train["label"], seed)
    return model.predict_proba(feature_matrix(test, kind))[:, 1]


def evaluate(test: dict, scores: np.ndarray, method: str) -> list[dict]:
    """Global and per-tier metrics, plus the macro-average over proteins -- the last
    one matters because a few variant-rich proteins otherwise dominate the pooled AUROC."""
    y = test["label"]
    rows = [{
        "method": method, "tier": "all", "n": len(y),
        "auroc": safe_auroc(y, scores), "auprc": safe_auprc(y, scores),
    }]
    for tier in TIER_ORDER:
        m = test["tier"] == tier
        if not m.any():
            continue
        rows.append({
            "method": method, "tier": tier, "n": int(m.sum()),
            "auroc": safe_auroc(y[m], scores[m]), "auprc": safe_auprc(y[m], scores[m]),
        })

    per_protein = []
    for pid in np.unique(test["protein_id"]):
        m = test["protein_id"] == pid
        a = safe_auroc(y[m], scores[m])
        if not np.isnan(a):
            per_protein.append(a)
    rows.append({
        "method": method, "tier": "macro_per_protein", "n": len(per_protein),
        "auroc": float(np.mean(per_protein)) if per_protein else np.nan, "auprc": np.nan,
    })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--tag", required=True, help="name for this run, used in output filenames")
    ap.add_argument("--augment", type=Path, nargs="*", default=[],
                    help="feature files of synthetic variants to append to the training "
                         "set; the test set is never augmented")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    n_real = len(train["label"])
    if args.augment:
        train = concat_features([train] + [load(p) for p in args.augment])
        # A synthetic variant that duplicates a test variant would be direct leakage.
        test_keys = set(zip(test["protein_id"], test["mutant"]))
        train_keys = list(zip(train["protein_id"], train["mutant"]))
        overlap = sum(1 for k in train_keys[n_real:] if k in test_keys)
        if overlap:
            raise SystemExit(
                f"{overlap} synthetic variants collide with test variants -- refusing to "
                f"train on a leaking set"
            )
        print(f"augmented: {n_real:,} real + {len(train['label']) - n_real:,} synthetic")
    print(f"train {len(train['label']):,} variants | test {len(test['label']):,} variants")

    rows: list[dict] = []
    rows += evaluate(test, pathogenicity_score(test), "zero_shot")
    for kind in ("mut", "delta", "combo"):
        rows += evaluate(test, per_protein_scores(train, test, kind, args.seed),
                         f"per_protein_logreg_{kind}")
        rows += evaluate(test, pooled_scores(train, test, kind, args.seed),
                         f"pooled_logreg_{kind}")

    table = pd.DataFrame(rows)
    (RESULTS / "tables").mkdir(parents=True, exist_ok=True)
    out_csv = RESULTS / "tables" / f"metrics_{args.tag}.csv"
    table.to_csv(out_csv, index=False)
    (RESULTS / "tables" / f"metrics_{args.tag}.json").write_text(
        json.dumps({"tag": args.tag, "seed": args.seed,
                    "train": str(args.train), "test": str(args.test),
                    "rows": rows}, indent=2, default=float)
    )

    pivot = table.pivot(index="method", columns="tier", values="auroc")
    cols = [c for c in ["ultra_sparse", "sparse", "moderate", "rich", "all",
                        "macro_per_protein"] if c in pivot.columns]
    print()
    print(pivot[cols].to_string(float_format=lambda v: f"{v:.4f}"))
    print(f"\nwrote -> {out_csv}")


if __name__ == "__main__":
    main()
