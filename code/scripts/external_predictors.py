"""Where does the recommended estimator sit against the predictors laboratories already use?

The study's positive recommendation is to fit one classifier across all genes. A reader
will ask how that compares with CADD, REVEL, PolyPhen-2, EVE and the rest. ProteinGym
publishes precomputed scores for its clinical benchmark (from dbNSFP 4.4a plus its own
zero-shot baselines), so the comparison costs no compute: every predictor is scored on
exactly our held-out variants, gene by gene, exactly as our own estimators are.

Two choices decide whether the comparison is fair, and both are made in advance.

Orientation. Some scores rise with pathogenicity and some fall. Each predictor's sign is
fixed on the *training* split, never on the test split, so no test label informs it.

Coverage. dbNSFP predictors are missing for some variants. Each predictor is compared on
the variants it covers, and our estimators are rescored on that same subset, so a
predictor is never credited or penalised for the variants it skips. Coverage is reported.

Leakage. Many of these predictors were trained on curated pathogenic-variant databases
(ClinVar, HGMD, UniProt), so they may have seen the very variants in this test set. Their
numbers are an upper bound, not a fair comparison, and the table marks them. The fair
comparators are the ones that never saw clinical labels.

Outputs (results/tables/):
    external_predictors_<tag>.csv  -- per predictor: coverage, macro per-gene AUROC,
                                      paired difference against the pooled classifier
    external_predictors_<tag>.md   -- the same, with the reading
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    load,
    pathogenicity_score,
    per_protein_scores,
    pooled_scores,
    safe_auroc,
)
from scripts.significance import paired_test  # noqa: E402

TABLES = ROOT / "results" / "tables"
SCORES = ROOT / "data" / "raw" / "proteingym" / "zs_clinical"
# Written by scripts/alphamissense_scores.py, joined on identical protein sequence.
ALPHAMISSENSE = ROOT / "data" / "raw" / "alphamissense" / "benchmark_scores.csv"
META = {"Unnamed: 0", "protein", "protein_sequence", "mutant", "mutated_sequence",
        "DMS_bin_score"}

# Trained, wholly or partly, on curated pathogenic/benign variant labels (ClinVar, HGMD,
# UniProt/SwissVar/HumVar). They may have seen these test variants, so they are an upper
# bound. Sources are each tool's own paper as summarised in dbNSFP 4.x.
CLINICAL_LABELS = {
    "ClinPred", "MetaRNN", "REVEL", "VARITY (R)", "VARITY (ER)", "BayesDel (addAF)",
    "BayesDel (noAF)", "MutPred", "VEST4", "DEOGEN2", "gMVP", "MPC", "MutationTaster",
    "FATHMM", "PolyPhen2 (HDIV)", "PolyPhen2 (HVAR)",
}


def external_scores(proteins: set[str]) -> pd.DataFrame:
    frames = []
    for pid in sorted(proteins):
        f = SCORES / f"{pid}.csv"
        if f.exists():
            frames.append(pd.read_csv(f).drop(columns=["Unnamed: 0", "protein_sequence",
                                                       "mutated_sequence"],
                                              errors="ignore"))
    if not frames:
        raise SystemExit(f"no score files under {SCORES}; see the module docstring")
    ext = pd.concat(frames, ignore_index=True)
    # AlphaMissense postdates dbNSFP 4.4a, so it is not in ProteinGym's files. It is
    # added as one more column where its scores have been joined; a protein whose UniProt
    # sequence differs from the benchmark's carries no score rather than a misplaced one.
    if ALPHAMISSENSE.exists():
        am = pd.read_csv(ALPHAMISSENSE)
        ext = ext.merge(am, on=["protein", "mutant"], how="left")
    else:
        print(f"note: {ALPHAMISSENSE} absent; AlphaMissense omitted", flush=True)
    return ext


def lookup(d: dict, ext: pd.DataFrame, col: str) -> np.ndarray:
    m = dict(zip(zip(ext["protein"], ext["mutant"]), ext[col]))
    return np.array([m.get((p, v), np.nan) for p, v in zip(d["protein_id"], d["mutant"])],
                    dtype=float)


def per_gene(test: dict, scores: np.ndarray, mask: np.ndarray) -> dict[str, float]:
    out = {}
    for pid in np.unique(test["protein_id"][mask]):
        m = mask & (test["protein_id"] == pid)
        a = safe_auroc(test["label"][m], scores[m])
        if not np.isnan(a):
            out[pid] = a
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--model", default="ESM2-150M")
    ap.add_argument("--tag", default="150m")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    ext = external_scores(set(test["protein_id"]) | set(train["protein_id"]))
    predictors = [c for c in ext.columns if c not in META]

    ours = {
        f"pooled ({args.model})": pooled_scores(train, test, args.kind, args.seed),
        f"per-gene ({args.model})": per_protein_scores(train, test, args.kind, args.seed),
        f"zero-shot ({args.model})": pathogenicity_score(test),
    }
    pooled_name = next(iter(ours))
    everything = np.ones(len(test["label"]), bool)

    rows = []
    for name, s in ours.items():
        pg = per_gene(test, s, everything)
        rows.append({"predictor": name, "clinical_labels": False, "flipped": False,
                     "variant_coverage": 1.0, "n_genes": len(pg),
                     "macro_auroc": float(np.mean(list(pg.values()))),
                     "pooled_on_subset": np.nan, "delta_vs_pooled": np.nan,
                     "n_changed": 0, "p_vs_pooled": np.nan,
                     "global_auroc": safe_auroc(test["label"], s)})

    for col in predictors:
        tr, te = lookup(train, ext, col), lookup(test, ext, col)
        ok_tr = ~np.isnan(tr)
        if ok_tr.sum() < 50 or len(np.unique(train["label"][ok_tr])) < 2:
            continue
        flipped = safe_auroc(train["label"][ok_tr], tr[ok_tr]) < 0.5
        if flipped:
            te = -te
        covered = ~np.isnan(te)
        if covered.sum() < 50:
            continue
        theirs = per_gene(test, np.nan_to_num(te), covered)
        pooled = per_gene(test, ours[pooled_name], covered)
        keys = sorted(set(theirs) & set(pooled))
        delta, n_changed, p = paired_test(np.array([theirs[k] for k in keys]),
                                          np.array([pooled[k] for k in keys]))
        rows.append({
            "predictor": col, "clinical_labels": col in CLINICAL_LABELS,
            "flipped": bool(flipped), "variant_coverage": float(covered.mean()),
            "n_genes": len(keys),
            "macro_auroc": float(np.mean([theirs[k] for k in keys])),
            "pooled_on_subset": float(np.mean([pooled[k] for k in keys])),
            "delta_vs_pooled": delta, "n_changed": n_changed, "p_vs_pooled": p,
            "global_auroc": safe_auroc(test["label"][covered], te[covered]),
        })

    table = pd.DataFrame(rows)
    head, rest = table.iloc[:len(ours)], table.iloc[len(ours):]
    rest = rest.sort_values(["clinical_labels", "macro_auroc"], ascending=[True, False])
    table = pd.concat([head, rest], ignore_index=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"external_predictors_{args.tag}.csv", index=False)

    fair = rest[~rest.clinical_labels]
    best_fair = fair.iloc[0] if len(fair) else None
    beaten = int(((fair.delta_vs_pooled < 0) & (fair.p_vs_pooled < 0.05)).sum())
    beats = int(((fair.delta_vs_pooled > 0) & (fair.p_vs_pooled < 0.05)).sum())
    lines = [
        f"# The recommended estimator against published predictors ({args.model})",
        "",
        f"{len(test['label']):,} held-out variants. Every AUROC is macro-averaged within "
        "genes. Each external predictor is compared on the variants it covers, with the "
        "pooled classifier rescored on that same subset (`pooled_on_subset`); "
        "`delta_vs_pooled` is predictor minus pooled, paired over genes, Wilcoxon "
        "signed-rank. Orientation was fixed on the training split (`flipped`).",
        "",
        "`clinical_labels` marks predictors trained on curated pathogenic-variant "
        "databases. They may have seen these test variants, so their numbers are an "
        "upper bound rather than a fair comparison.",
        "",
        table.to_markdown(index=False, floatfmt=".4f"),
        "",
        "## Reading this",
        "",
    ]
    if best_fair is not None:
        lines.append(
            f"Among the {len(fair)} predictors that never saw clinical labels, the "
            f"strongest per gene is **{best_fair.predictor}** at "
            f"{best_fair.macro_auroc:.4f}, against {best_fair.pooled_on_subset:.4f} for "
            f"the pooled classifier on the same variants. The pooled classifier is "
            f"significantly better than {beaten} of them and significantly worse than "
            f"{beats} (p < 0.05, uncorrected).")
    if beats > beaten:
        verdict = (
            "Pooling is the better of the two ways to train on this benchmark's labels, "
            "and that is all it is. Most established predictors that never saw clinical "
            "labels rank variants better per gene, so the recommendation is a statement "
            "about how to train a classifier in this regime, not about what a laboratory "
            "should use.")
    else:
        verdict = (
            "Pooling holds its own against established predictors that never saw "
            "clinical labels. It was trained on this benchmark's own training split, so "
            "the claim is limited to this benchmark.")
    lines += ["", verdict]
    (TABLES / f"external_predictors_{args.tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
