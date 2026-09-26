"""Compare experiment arms against the baseline and report signed effects.

The paper's result is not "the augmented model scored X" -- it is the *difference*
between arms on an identical test set, per sparsity tier, with its sign. This script
assembles that table from the per-arm metric files written by ``models/train_eval.py``.

Effects are reported as AUROC deltas against the named baseline arm, alongside the
label-noise floor measured from ClinVar inter-laboratory disagreement, so a delta can
immediately be read as meaningful or as within the uncertainty of the labels themselves.

Usage
-----
    uv run python scripts/compare_arms.py --baseline baseline --arms aug_1x aug_5x
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
PROCESSED = ROOT / "data" / "processed"

TIER_COLUMNS = ["ultra_sparse", "sparse", "moderate", "rich", "all", "macro_per_protein"]


def load_arm(tag: str) -> pd.DataFrame:
    path = TABLES / f"metrics_{tag}.csv"
    if not path.exists():
        raise SystemExit(f"missing {path} -- run models/train_eval.py --tag {tag} first")
    return pd.read_csv(path).assign(arm=tag)


def noise_floor() -> float | None:
    """Fraction of matched variants that ClinVar submitters disagree about."""
    contested = PROCESSED / "clinvar_contested.parquet"
    overlap = PROCESSED / "clinvar_overlap.parquet"
    if not (contested.exists() and overlap.exists()):
        return None
    return len(pd.read_parquet(contested, columns=["mutant"])) / len(
        pd.read_parquet(overlap, columns=["mutant"])
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline", default="baseline")
    ap.add_argument("--arms", nargs="+", required=True)
    ap.add_argument("--method", default="per_protein_logreg_combo",
                    help="which classifier's rows to compare")
    ap.add_argument("--out", default="arm_comparison")
    args = ap.parse_args()

    frames = [load_arm(args.baseline)] + [load_arm(a) for a in args.arms]
    everything = pd.concat(frames, ignore_index=True)

    subset = everything[everything["method"] == args.method]
    if subset.empty:
        available = sorted(everything["method"].unique())
        raise SystemExit(f"no rows for method {args.method!r}; available: {available}")

    auroc = subset.pivot_table(index="arm", columns="tier", values="auroc")
    cols = [c for c in TIER_COLUMNS if c in auroc.columns]
    auroc = auroc[cols]

    if args.baseline not in auroc.index:
        raise SystemExit(f"baseline arm {args.baseline!r} produced no rows")
    delta = auroc.subtract(auroc.loc[args.baseline], axis=1).drop(index=args.baseline)

    TABLES.mkdir(parents=True, exist_ok=True)
    auroc.to_csv(TABLES / f"{args.out}_auroc.csv")
    delta.to_csv(TABLES / f"{args.out}_delta.csv")

    floor = noise_floor()
    lines = [
        f"# Arm comparison ({args.method})",
        "",
        "## AUROC by sparsity tier",
        "",
        auroc.to_markdown(floatfmt=".4f"),
        "",
        f"## Change against `{args.baseline}`",
        "",
        delta.to_markdown(floatfmt="+.4f"),
        "",
    ]
    if floor is not None:
        lines += [
            "## Context: label reliability",
            "",
            f"**{floor:.1%}** of matched benchmark variants are classified inconsistently "
            "by the submitting laboratories themselves (ClinVar `conflicting "
            "classifications of pathogenicity`).",
            "",
            f"Largest absolute effect observed here: **{delta.abs().to_numpy().max():.4f}** "
            "AUROC.",
            "",
            "**These two numbers are not directly comparable** -- one is a fraction of "
            "variants, the other an AUROC difference, and dividing or ranking them would "
            "be a unit error. The contested fraction is reported alongside only to say how "
            "much of the test set rests on labels that clinical laboratories dispute.",
            "",
            "The valid way to use it is a sensitivity analysis: re-evaluate every arm on a "
            "test set with the contested variants removed, and check whether the ranking "
            "of arms survives. Until that is run, an effect cannot be claimed to exceed "
            "the labelling uncertainty.",
            "",
        ]
    (TABLES / f"{args.out}.md").write_text("\n".join(lines) + "\n")

    print(auroc.to_string(float_format=lambda v: f"{v:.4f}"))
    print()
    print("delta vs", args.baseline)
    print(delta.to_string(float_format=lambda v: f"{v:+.4f}"))
    print(f"\nwrote -> {TABLES}/{args.out}.md")


if __name__ == "__main__":
    main()
