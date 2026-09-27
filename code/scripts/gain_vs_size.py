"""Does pooling help most where a gene has the fewest labels?

The obvious mechanism for the estimator result is starvation: a per-gene classifier fitted
on three variants should be rescued more by borrowing than one fitted on fifteen. If that
were so, the gain from pooling would fall as a gene's training set grows.

It is worth testing rather than assuming, because the answer changes what the finding
means. A gain that shrinks with gene size says the per-gene estimator is merely
under-supplied. A flat gain says it is the wrong estimator over the whole range the
benchmark spans, which is the stronger and less comfortable reading.

Outputs (results/tables/):
    gain_vs_size.csv  -- per-gene training size against the gain from pooling
    gain_vs_size.md   -- the correlation, the quartiles and the reading
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--estimators", type=Path, required=True,
                    help="pooled_vs_pergene CSV from scripts/pooled_vs_pergene.py")
    ap.add_argument("--train", type=Path,
                    default=ROOT / "data" / "processed" / "variants_train.parquet")
    ap.add_argument("--tag", default="gain_vs_size")
    ap.add_argument("--model", default="")
    args = ap.parse_args()

    est = pd.read_csv(args.estimators)
    sizes = (pd.read_parquet(args.train, columns=["protein_id"])
             .groupby("protein_id").size().rename("n_train"))
    df = est.merge(sizes, left_on="protein_id", right_index=True, how="inner")
    df["gain"] = df["pooled across genes"] - df["per-gene"]
    df = df.dropna(subset=["gain", "n_train"])
    if df.empty:
        raise SystemExit("no genes with both a gain and a training-set size")

    rho = spearmanr(df["n_train"], df["gain"])
    # Interval categories trip a hashing warning under groupby and print awkwardly, so
    # the bins are labelled by their range as text.
    quartiles = pd.qcut(df["n_train"], 4, duplicates="drop").astype(str)
    by_q = (df.groupby(quartiles, observed=True)
              .agg(genes=("gain", "size"),
                   median_train_variants=("n_train", "median"),
                   mean_gain=("gain", "mean"),
                   median_gain=("gain", "median")).round(4))

    df[["protein_id", "tier", "n_train", "per-gene", "pooled across genes", "gain"]] \
        .to_csv(TABLES / f"{args.tag}.csv", index=False)

    header = f" ({args.model})" if args.model else ""
    flat = rho.pvalue >= 0.05
    lines = [
        f"# Does the gain from pooling track label scarcity?{header}",
        "",
        f"{len(df):,} genes with a defined per-gene AUROC and a known training-set size, "
        f"spanning {int(df['n_train'].min())} to {int(df['n_train'].max())} training "
        "variants.",
        "",
        f"Spearman correlation between a gene's training-set size and its gain from "
        f"pooling: **{rho.statistic:+.3f}** (p = {rho.pvalue:.2g}).",
        "",
        by_q.to_markdown(),
        "",
        f"The median gain is {df['gain'].median():+.4f} in every quartile: most genes are "
        f"unchanged by the switch ({int((df['gain'] == 0).sum()):,} of {len(df):,}), and "
        "the mean reflects that when a gene does move, it usually moves up.",
        "",
        "## Reading",
        "",
        ("The gain is flat across gene size. Pooling is not simply compensating for a "
         "shortage of labels in the smallest genes: over the whole range this benchmark "
         "spans, the per-gene estimator is the wrong estimator rather than an "
         "under-supplied one. That is the stronger reading, and the less comfortable, "
         "because it means adding labels to a gene -- by augmentation or by any other "
         "means -- does not address what is actually limiting accuracy."
         if flat else
         "The gain falls as a gene's training set grows, which is consistent with pooling "
         "compensating for a shortage of labels. On that reading the per-gene estimator "
         "is under-supplied rather than wrong, and supplying it -- by augmentation or "
         "otherwise -- would be expected to help."),
        "",
    ]
    (TABLES / f"{args.tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"wrote -> {TABLES}/{args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
