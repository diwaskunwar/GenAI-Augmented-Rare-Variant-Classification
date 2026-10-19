"""Do the conclusions hold on variants classified after the ones they were built on?

Every result in this study is measured on one benchmark, assembled at one moment. The
obvious objection is that it may describe that snapshot rather than the problem: label
quality in ClinVar improves over time as submissions accumulate and are re-reviewed, so a
conclusion drawn from older classifications need not hold for the ones a laboratory would
encounter now.

This is the cheapest available test of that. ClinVar records ``LastEvaluated`` for each
variant, so the held-out set can be cut at a date and the same comparisons rerun on each
side. Nothing is retrained: the models are fitted exactly as before and only the
evaluation set is partitioned, which is the point --- the question is whether what we
measured depends on which vintage of labels we measured it against.

A word on what ``LastEvaluated`` is and is not. It is the date a submitter last assessed
the variant, not the date it entered the archive, and a variant re-reviewed last year
appears recent even if first deposited a decade ago. So this is a test of label recency,
not a true prospective holdout; the honest framing is that recent labels are the ones
most likely to reflect current practice, and the conclusions should survive on them.

Outputs (results/tables/):
    temporal_sensitivity.csv  -- per arm and era, AUROC and the paired per-gene delta
    temporal_sensitivity.md   -- whether any conclusion depends on the era
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    concat_features,
    load,
    pathogenicity_score,
    per_protein_scores,
    pooled_scores,
    safe_auroc,
)

RAW = ROOT / "data" / "raw" / "clinvar"
PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
TIERS = ["ultra_sparse", "sparse"]


def evaluation_dates() -> dict[tuple[str, str], pd.Timestamp]:
    """Map each matched variant to the date its classification was last evaluated.

    The join goes through the cross-check table rather than re-parsing the VCF, because
    that table already carries the protein/mutant to VariationID correspondence this
    study uses everywhere else. Using a second, differently derived correspondence here
    would risk the two disagreeing silently.
    """
    overlap = PROCESSED / "clinvar_overlap.parquet"
    summary = RAW / "variant_summary.txt.gz"
    for path in (overlap, summary):
        if not path.exists():
            raise SystemExit(f"missing {path} -- run scripts/clinvar_crosscheck.py first")

    keys = pd.read_parquet(overlap, columns=["protein_id", "mutant", "VariationID"])
    dates = pd.read_csv(summary, sep="\t", low_memory=False,
                        usecols=["VariationID", "LastEvaluated", "Assembly"])
    # variant_summary carries one row per assembly; the dates agree, so either will do.
    dates = dates[dates["Assembly"] == "GRCh38"].drop(columns="Assembly")
    dates["LastEvaluated"] = pd.to_datetime(dates["LastEvaluated"], errors="coerce",
                                            format="mixed")
    dates = dates.dropna(subset=["LastEvaluated"]).drop_duplicates("VariationID")

    # clinvar_overlap stores VariationID as a string and variant_summary parses it as
    # int64, so the merge raises rather than returning an empty frame. Coerce both to a
    # nullable integer: a silent empty join here would read as "no variant has a date".
    for frame in (keys, dates):
        frame["VariationID"] = pd.to_numeric(
            frame["VariationID"], errors="coerce").astype("Int64")
    before = len(keys)
    keys = keys.dropna(subset=["VariationID"])
    if len(keys) < before:
        print(f"dropped {before - len(keys)} rows with an unparseable VariationID",
              flush=True)

    merged = keys.merge(dates, on="VariationID", how="inner")
    if merged.empty:
        raise SystemExit(
            "no variant in clinvar_overlap matched a dated record in variant_summary; "
            "the two files disagree about VariationID and the temporal split would be "
            "silently empty")
    return dict(zip(zip(merged["protein_id"], merged["mutant"]),
                    merged["LastEvaluated"]))


def per_gene_auroc(test: dict, scores: np.ndarray, mask: np.ndarray) -> dict[str, float]:
    out = {}
    for pid in np.unique(test["protein_id"][mask]):
        m = mask & (test["protein_id"] == pid)
        if m.sum() < 2:
            continue
        a = safe_auroc(test["label"][m], scores[m])
        if not np.isnan(a):
            out[pid] = a
    return out


def paired(a: dict[str, float], b: dict[str, float]) -> tuple[float, float, int]:
    keys = [k for k in a if k in b]
    if len(keys) < 6:
        return (np.nan, np.nan, len(keys))
    x = np.array([a[k] for k in keys])
    y = np.array([b[k] for k in keys])
    diff = x - y
    p = (float(wilcoxon(x, y, zero_method="wilcox").pvalue)
         if (diff != 0).sum() >= 6 else np.nan)
    return (float(diff.mean()), p, len(keys))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--arms", nargs="*", default=[],
                    help="name=path_to_synthetic_features, as significance.py takes")
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--cutoff", default="2020-01-01",
                    help="variants last evaluated on or after this date are 'recent'")
    ap.add_argument("--model", default="")
    ap.add_argument("--tag", default="temporal_sensitivity")
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    dates = evaluation_dates()
    cutoff = pd.Timestamp(args.cutoff)

    stamped = np.array([dates.get((p, m), pd.NaT)
                        for p, m in zip(test["protein_id"], test["mutant"])])
    known = np.array([not pd.isna(d) for d in stamped])
    recent = np.array([bool(not pd.isna(d) and d >= cutoff) for d in stamped])
    older = known & ~recent

    print(f"{known.sum():,} of {len(known):,} held-out variants carry a date; "
          f"{recent.sum():,} on or after {cutoff.date()}, {older.sum():,} before",
          flush=True)
    if recent.sum() < 50 or older.sum() < 50:
        raise SystemExit("one era has too few variants to compare; choose another cutoff")

    eras = {"recent": recent, "older": older, "all dated": known}

    # The estimator comparison, which is the study's positive recommendation, and then
    # each augmentation arm against the real-data-only baseline.
    rows = []
    zero = pathogenicity_score(test)
    base_per_gene = per_protein_scores(train, test, args.kind, args.seed)
    base_pooled = pooled_scores(train, test, args.kind, args.seed)

    for era, mask in eras.items():
        pg = per_gene_auroc(test, base_per_gene, mask)
        pl = per_gene_auroc(test, base_pooled, mask)
        zs = per_gene_auroc(test, zero, mask)
        delta, p, n = paired(pl, pg)
        zdelta, zp, _ = paired(pl, zs)
        rows.append({
            "comparison": "pooled minus per-gene", "era": era,
            "n_variants": int(mask.sum()), "n_genes": n,
            "delta": delta, "p_value": p,
            "secondary_delta": zdelta, "secondary_p": zp,
        })

    for spec in args.arms:
        name, _, path = spec.partition("=")
        if not path:
            raise SystemExit(f"--arms entries must be name=path, got {spec!r}")
        aug = per_protein_scores(concat_features([train, load(Path(path))]),
                                 test, args.kind, args.seed)
        for era, mask in eras.items():
            arm = per_gene_auroc(test, aug, mask)
            base = per_gene_auroc(test, base_per_gene, mask)
            delta, p, n = paired(arm, base)
            rows.append({
                "comparison": name, "era": era,
                "n_variants": int(mask.sum()), "n_genes": n,
                "delta": delta, "p_value": p,
                "secondary_delta": np.nan, "secondary_p": np.nan,
            })

    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / f"{args.tag}.csv", index=False)

    header = f" ({args.model})" if args.model else ""
    lines = [
        f"# Do the conclusions depend on when the labels were assigned?{header}",
        "",
        f"Held-out variants split at `LastEvaluated` = {cutoff.date()}: "
        f"{int(recent.sum()):,} recent, {int(older.sum()):,} older, "
        f"{int((~known).sum()):,} undated and excluded. Nothing is retrained; only the "
        "evaluation set is partitioned.",
        "",
        table.to_markdown(index=False, floatfmt=".4f"),
        "",
        "## Reading this",
        "",
        "`delta` is the mean paired difference in per-gene AUROC within the era, with a "
        "Wilcoxon signed-rank test over genes. For the estimator row, "
        "`secondary_delta` is the pooled model against the untrained zero-shot score.",
        "",
    ]

    estimator = table[table["comparison"] == "pooled minus per-gene"].dropna(
        subset=["delta"])
    if len(estimator) and set(np.sign(estimator["delta"])) == {1.0}:
        worst = estimator.loc[estimator["delta"].idxmin()]
        lines += [
            f"**The estimator result holds in every era.** The smallest advantage of "
            f"pooling over per-gene fitting is {worst['delta']:+.4f} "
            f"({worst['era']}, p = {worst['p_value']:.3g}), so the study's positive "
            "recommendation does not depend on the vintage of the labels it was measured "
            "against.",
            "",
        ]
    elif len(estimator):
        lines += [
            "**The estimator result does not hold in every era.** At least one era "
            "reverses the direction, which would mean the recommendation is a property "
            "of when the benchmark's labels were assigned and the manuscript must say "
            "so.",
            "",
        ]

    arms = table[table["comparison"] != "pooled minus per-gene"]
    flipped = [name for name, g in arms.groupby("comparison")
               if len(set(np.sign(g["delta"].dropna()))) > 1]
    if flipped:
        lines += [
            "**Augmentation arms that change sign between eras:** "
            + ", ".join(f"`{n}`" for n in flipped)
            + ". An arm whose direction depends on label vintage is not measuring a "
              "property of the method.",
            "",
        ]
    elif len(arms):
        lines += ["No augmentation arm changes sign between eras.", ""]

    (TABLES / f"{args.tag}.md").write_text("\n".join(lines))
    print(table.to_string(index=False))
    print(f"\nwrote -> {TABLES / args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
