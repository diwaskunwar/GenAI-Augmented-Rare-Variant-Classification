"""Compare training one classifier per gene against training one across all genes.

The study's headline configuration is a per-gene classifier: a laboratory has a handful of
classified variants in one gene and fits a model on them. Augmentation exists to enlarge
that handful. But the metric tables contain a second configuration that was computed all
along and never examined -- a single classifier fitted across every gene, then applied to
each gene's held-out variants.

If the pooled estimator wins, the conclusion is not "synthesise more variants for this
gene". It is "borrow the variants you already have from other genes", which needs no
generative model and no invented labels. That is a different recommendation entirely, so it
deserves the same test the augmentation arms got: paired, gene by gene, with an interval.

This is *not* the pooling artefact of Section 3.4. That concerns how scores are
*summarised* -- one pooled AUROC over all variants against the mean of per-gene AUROCs on
the same scores. This script concerns how the classifier is *fitted*. Both are evaluated
here by the same per-gene measure, so the comparison is about the estimator alone.

``--cold-start N`` adds the case that matters most and is easiest to overlook. The pooled
model above saw each gene's own training variants, so it does not answer what happens to a
gene that arrives newly implicated with nothing classified in it at all. That gene is also
the one augmentation cannot help by construction: with no real variants, there is nothing
to generate from. The cold-start estimator refits on every *other* gene and scores the
held-out one, which is the honest form of the question.

Outputs (results/tables/):
    pooled_vs_pergene.csv  -- per-gene AUROC under each estimator
    pooled_vs_pergene.md   -- the paired tests and what they imply
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_backend

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    feature_matrix,
    fit_logreg,
    load,
    pathogenicity_score,
    per_protein_scores,
    pooled_scores,
    safe_auroc,
)
from scripts.significance import paired_test  # noqa: E402

TABLES = ROOT / "results" / "tables"


def leave_one_gene_out_scores(train: dict, test: dict, kind: str, seed: int,
                              genes: list[str], n_jobs: int = -1) -> np.ndarray:
    """Score each gene with a model fitted on every *other* gene's variants.

    This is the cold-start case, and it is the one rare-disease genetics actually faces: a
    gene arrives with no classified variants at all, so there is nothing to fit on and
    nothing to augment. The ordinary pooled model does not answer it, because that model
    saw the gene's own training variants. Removing them turns the comparison into the
    honest question --- can the rest of the panel score a gene it has never seen?

    Refitting once per gene is the cost. It is why the caller can restrict `genes` to a
    sample: the test is paired across genes, so a few hundred is ample. The fits are
    independent, so they run in parallel; on eight cores that turns an hour into minutes,
    which is the difference between a check that gets run and one that does not.
    """
    xtr_all, xte_all = feature_matrix(train, kind), feature_matrix(test, kind)

    def fit_one(pid: str) -> tuple[np.ndarray, np.ndarray] | None:
        held_out = train["protein_id"] != pid
        y = train["label"][held_out]
        if len(np.unique(y)) < 2:
            return None
        model = fit_logreg(xtr_all[held_out], y, seed)
        te = np.flatnonzero(test["protein_id"] == pid)
        return te, model.predict_proba(xte_all[te])[:, 1]

    # `inner_max_num_threads=1` matters more than it looks. Each fit already saturates a
    # core through BLAS, so letting every worker spawn its own thread pool oversubscribes
    # the machine badly -- a load average near 23 on eight cores, measured. One thread per
    # worker keeps the parallelism where it belongs, across genes.
    with parallel_backend("loky", inner_max_num_threads=1):
        results = Parallel(n_jobs=n_jobs)(delayed(fit_one)(pid) for pid in genes)

    scores = np.full(len(test["label"]), np.nan, dtype=float)
    for result in results:
        if result is not None:
            idx, values = result
            scores[idx] = values
    return scores


def per_gene_auroc(test: dict, scores: np.ndarray) -> dict[str, float]:
    """AUROC within each gene, skipping genes this estimator did not score.

    The cold-start estimator refits once per gene and so is evaluated on a sample; its
    score vector is NaN everywhere else. Those genes are absent from the result rather
    than scored as chance, which would quietly dilute every average it appears in.
    """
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
    """Mean difference, p-value, and the win/tie/loss counts over shared genes."""
    keys = sorted(set(a) & set(b))
    x = np.array([a[k] for k in keys])
    y = np.array([b[k] for k in keys])
    # Rounded as paired_test rounds, so a gene counted as tied is one the test drops.
    diff = np.round(x - y, 10)
    wins = int((diff > 0).sum())
    ties = int((diff == 0).sum())
    losses = int((diff < 0).sum())
    delta, _, p = paired_test(x, y)
    return delta, p, wins, ties, losses


def bootstrap_mean_ci(values: np.ndarray, n_boot: int,
                      rng: np.random.Generator) -> tuple[float, float]:
    """Percentile interval on a mean of per-gene differences, resampling genes."""
    if len(values) < 3:
        return (np.nan, np.nan)
    draws = rng.choice(values, size=(n_boot, len(values)), replace=True).mean(axis=1)
    return (float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5)))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--tag", default="pooled_vs_pergene")
    ap.add_argument("--min-test-variants", type=int, default=0, metavar="K",
                    help="restrict every comparison to genes with at least K held-out "
                         "variants. Section 3.5 of the paper shows per-gene AUROC is "
                         "degenerate below about four, so this is the check that the "
                         "estimator result is not an artefact of the genes it warns about")
    ap.add_argument("--jobs", type=int, default=-1,
                    help="parallel workers for the cold-start refits (-1 = all cores)")
    ap.add_argument("--model", default="", help="model name for the report header")
    ap.add_argument("--cold-start", type=int, default=0, metavar="N",
                    help="also evaluate the cold-start case on N sampled genes: each is "
                         "scored by a model fitted on every other gene, so the gene "
                         "itself contributes no labels. 0 disables; refitting is once "
                         "per gene, so this is the expensive option here")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    rng = np.random.default_rng(args.seed)

    if args.min_test_variants:
        # Dropping genes rather than down-weighting them: a gene with two held-out
        # variants has an AUROC that takes two values, and no weighting makes that
        # measurement informative. Training data is untouched, so only the evaluation set
        # narrows.
        sizes = pd.Series(test["protein_id"]).value_counts()
        keep_genes = set(sizes[sizes >= args.min_test_variants].index)
        mask = np.array([p in keep_genes for p in test["protein_id"]])
        print(f"min-test-variants={args.min_test_variants}: keeping "
              f"{len(keep_genes):,} of {len(sizes):,} genes "
              f"({mask.sum():,} of {len(mask):,} test variants)", flush=True)
        test = {k: v[mask] for k, v in test.items()}

    estimators = {
        "per-gene": per_protein_scores(train, test, args.kind, args.seed),
        "pooled across genes": pooled_scores(train, test, args.kind, args.seed),
        "zero-shot (untrained)": pathogenicity_score(test),
    }
    per_gene = {name: per_gene_auroc(test, s) for name, s in estimators.items()}

    cold_genes: list[str] = []
    if args.cold_start:
        # Sample from genes that have a defined per-gene AUROC; the rest cannot be scored
        # under any estimator and would only pad the count.
        eligible = sorted(per_gene["per-gene"])
        cold_genes = list(rng.choice(eligible,
                                     size=min(args.cold_start, len(eligible)),
                                     replace=False))
        print(f"cold start: refitting on {len(cold_genes)} held-out genes", flush=True)
        cold = leave_one_gene_out_scores(train, test, args.kind, args.seed, cold_genes,
                                         n_jobs=args.jobs)
        estimators["cold start (gene unseen)"] = cold
        per_gene["cold start (gene unseen)"] = {
            k: v for k, v in per_gene_auroc(test, cold).items() if k in set(cold_genes)}

    tier_of = {pid: test["tier"][test["protein_id"] == pid][0]
               for pid in np.unique(test["protein_id"])}

    rows = []
    for pid in sorted(set().union(*per_gene.values())):
        row = {"protein_id": pid, "tier": tier_of[pid],
               "n_test": int((test["protein_id"] == pid).sum())}
        for name, d in per_gene.items():
            row[name] = d.get(pid, np.nan)
        rows.append(row)
    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"{args.tag}.csv", index=False)

    header = f" ({args.model})" if args.model else ""
    restriction = (f", genes with at least {args.min_test_variants} held-out variants"
                   if args.min_test_variants else "")
    header = header[:-1] + restriction + ")" if header and restriction else header
    lines = [
        f"# One classifier per gene, or one across all of them?{header}",
        "",
        f"{len(table):,} genes with a defined per-gene AUROC; "
        f"{len(test['label']):,} test variants.",
        "",
        "Macro per-gene AUROC:",
        "",
    ]
    macro = {name: float(np.mean(list(d.values()))) for name, d in per_gene.items()}
    lines += [pd.Series(macro, name="macro per-gene AUROC").round(4).to_markdown(), ""]

    comparisons = [
        ("pooled across genes", "per-gene"),
        ("pooled across genes", "zero-shot (untrained)"),
        ("per-gene", "zero-shot (untrained)"),
    ]
    if cold_genes:
        comparisons += [
            ("cold start (gene unseen)", "zero-shot (untrained)"),
            ("cold start (gene unseen)", "per-gene"),
        ]
    lines += ["## Paired tests over genes", "",
              "| comparison | mean difference | 95% CI | better | tied | worse | p |",
              "|---|---|---|---|---|---|---|"]
    for better, worse in comparisons:
        delta, p, wins, ties, losses = paired(per_gene[better], per_gene[worse])
        keys = sorted(set(per_gene[better]) & set(per_gene[worse]))
        diffs = np.array([per_gene[better][k] - per_gene[worse][k] for k in keys])
        lo, hi = bootstrap_mean_ci(diffs, args.bootstrap, rng)
        pstr = "--" if np.isnan(p) else f"{p:.3g}"
        lines.append(f"| {better} vs {worse} | {delta:+.4f} | "
                     f"{lo:+.4f} to {hi:+.4f} | {wins} | {ties} | {losses} | {pstr} |")
    lines.append("")

    # Per tier, because the whole study is about the sparse end.
    lines += ["## By sparsity tier", ""]
    tier_rows = []
    for tier in ["ultra_sparse", "sparse"]:
        sub = table[table["tier"] == tier]
        if sub.empty:
            continue
        entry = {"tier": tier, "genes": len(sub)}
        for name in per_gene:
            entry[name] = sub[name].mean()
        pids = set(sub["protein_id"])
        delta, p, *_ = paired({k: v for k, v in per_gene["pooled across genes"].items()
                               if k in pids},
                              {k: v for k, v in per_gene["per-gene"].items() if k in pids})
        entry["pooled - per-gene"] = round(delta, 4)
        # Rounding a p-value of 1e-25 to four places prints "0", which reads as a missing
        # value rather than an overwhelming one. Format it as text instead.
        entry["p"] = "--" if np.isnan(p) else f"{p:.2g}"
        tier_rows.append(entry)
    lines += [pd.DataFrame(tier_rows).round(4).to_markdown(index=False), ""]

    if cold_genes:
        lines += [
            "## The cold-start case",
            "",
            f"Each of {len(cold_genes)} sampled genes was scored by a classifier fitted on "
            "every *other* gene, so the gene contributed no labels of its own. This is the "
            "situation a newly implicated rare-disease gene is in, and it is the one case "
            "augmentation cannot address at all: with nothing to augment, there is nothing "
            "to generate from.",
            "",
        ]

    best = max(macro, key=macro.get)
    lines += [
        "## What this means",
        "",
        f"The best estimator here is **{best}** ({macro[best]:.4f} macro per-gene AUROC).",
        "",
    ]
    if best == "pooled across genes":
        lines += [
            "That changes the recommendation this paper can make. If a single classifier "
            "fitted across every gene beats one fitted per gene, the answer to having a "
            "dozen labelled variants in a rare-disease gene is not to synthesise more of "
            "them -- it is to use the variants that already exist in other genes. That "
            "requires no generative model and invents no labels, which is precisely the "
            "step this study found to be the failure point.",
            "",
            "The per-gene estimator remains the right description of current laboratory "
            "practice, and it is the configuration augmentation is aimed at. The point is "
            "that the configuration itself, not the amount of data in it, is what limits "
            "accuracy here.",
            "",
        ]

    (TABLES / f"{args.tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:24]))
    print(f"wrote -> {TABLES}/{args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
