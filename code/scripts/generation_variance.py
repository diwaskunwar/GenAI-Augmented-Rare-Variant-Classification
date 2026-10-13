"""How much of a reported effect is just which synthetic variants got drawn?

Every augmentation number in this study rests on one sample. The generator proposes
substitutions stochastically, so a different random draw gives a different arm, a
different trained model and a different AUROC. Nothing in the paper has ever measured
that spread, which means no reported effect has ever been compared against it.

This script does the comparison. Given several arms that differ *only* in the generation
seed, it reports the mean, standard deviation and full range of the augmented-minus-
baseline delta per sparsity tier, and holds them up against the effects the manuscript
actually claims.

The verdict is blunt on purpose. If the spread across draws is as large as an effect the
paper reports, that effect is a property of one sample and the manuscript has to say so;
reporting it to four decimal places would be false precision. If the spread is small, the
single-draw numbers are safe and the paper can finally say why.

Usage
-----
    uv run python scripts/generation_variance.py \\
        --baseline esm150m_baseline --arms esm150m_neighbour_1x_unfiltered \\
        esm150m_neighbour_1x_seed1_unfiltered esm150m_neighbour_1x_seed2_unfiltered \\
        --tag generation_variance

Outputs (results/tables/):
    <tag>.csv  -- per tier: mean delta, SD, min, max across the draws
    <tag>.md   -- the same, with what it means for the claims that depend on it
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

TIERS = ["ultra_sparse", "sparse", "moderate", "rich", "all", "macro_per_protein"]


def load(tag: str, method: str) -> pd.Series:
    """AUROC per tier for one arm, indexed by tier."""
    path = TABLES / f"metrics_{tag}.csv"
    if not path.exists():
        raise SystemExit(f"missing {path} -- run models/train_eval.py --tag {tag} first")
    table = pd.read_csv(path)
    rows = table[table["method"] == method]
    if rows.empty:
        methods = ", ".join(sorted(table["method"].unique()))
        raise SystemExit(f"{path} has no rows for method {method!r}; it holds: {methods}")
    return rows.set_index("tier")["auroc"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--arms", nargs="+", required=True,
                    help="arms differing only in the generation seed; two is the minimum "
                         "that has a spread at all, and three or four is worth having")
    ap.add_argument("--method", default="per_protein_logreg_combo")
    ap.add_argument("--model", default="", help="model name for the report header")
    ap.add_argument("--claimed", type=float, default=None, metavar="D",
                    help="the largest effect the manuscript claims from a single draw. "
                         "The report says outright whether this survives the spread")
    ap.add_argument("--tag", default="generation_variance")
    args = ap.parse_args()

    if len(args.arms) < 2:
        raise SystemExit("at least two arms are needed; one draw has no spread")

    base = load(args.baseline, args.method)
    deltas = pd.DataFrame({arm: load(arm, args.method) - base for arm in args.arms})
    deltas = deltas.reindex([t for t in TIERS if t in deltas.index])

    summary = pd.DataFrame({
        "tier": deltas.index,
        "n_draws": deltas.notna().sum(axis=1).values,
        "mean_delta": deltas.mean(axis=1).values,
        # Sample SD: these draws are a sample from the generator, not the population of
        # every draw it could make, so the n-1 denominator is the right one.
        "sd_delta": deltas.std(axis=1, ddof=1).values,
        "min_delta": deltas.min(axis=1).values,
        "max_delta": deltas.max(axis=1).values,
    })
    summary["range_delta"] = summary["max_delta"] - summary["min_delta"]
    # A draw-to-draw sign flip is the strongest possible statement: the same experiment,
    # rerun with nothing changed but the seed, would have reported the opposite direction.
    summary["sign_flips"] = [
        bool((deltas.loc[t].dropna() > 0).any() and (deltas.loc[t].dropna() < 0).any())
        for t in deltas.index
    ]

    TABLES.mkdir(parents=True, exist_ok=True)
    summary.to_csv(TABLES / f"{args.tag}.csv", index=False)

    header = f" ({args.model})" if args.model else ""
    lines = [
        f"# How far apart are two draws of the same experiment?{header}",
        "",
        f"{len(args.arms)} arms that differ only in the generation seed, each trained and "
        f"evaluated identically against `{args.baseline}`. Every number is an AUROC "
        f"difference from that baseline, so 0 means the synthetic data changed nothing.",
        "",
        "## Per-draw deltas",
        "",
        deltas.round(4).to_markdown(),
        "",
        "## Spread",
        "",
        summary.to_markdown(index=False, floatfmt=".4f"),
        "",
    ]

    flipped = summary[summary["sign_flips"]]
    if len(flipped):
        tiers = ", ".join(f"`{t}`" for t in flipped["tier"])
        lines += [
            f"**The sign is not stable in {tiers}.** Reran with nothing changed but the "
            "random seed, the experiment would have reported augmentation helping in one "
            "draw and hurting in another. No claim about direction can rest on a single "
            "draw in those tiers.",
            "",
        ]
    else:
        lines += [
            "**No tier changes sign across draws.** The direction of the effect is a "
            "property of the method rather than of the sample, which is the weaker and "
            "more defensible thing to claim.",
            "",
        ]

    if args.claimed is not None:
        worst = float(summary["sd_delta"].max())
        tier = summary.loc[summary["sd_delta"].idxmax(), "tier"]
        # Reads in the direction of the claim: a claimed effect bigger than the spread
        # stands clear of it, one of the same order is indistinguishable from it.
        verdict = ("larger than" if abs(args.claimed) > worst else
                   "no larger than" if abs(args.claimed) > worst / 2 else "dwarfed by")
        lines += [
            "## Against what the manuscript claims",
            "",
            f"The largest single-draw effect the manuscript reports is "
            f"{args.claimed:+.4f}. The largest draw-to-draw standard deviation here is "
            f"{worst:.4f} (in `{tier}`), so that effect is {verdict} the noise introduced "
            "by resampling the synthetic data.",
            "",
        ]
        if abs(args.claimed) <= worst:
            lines += [
                "That is a problem for the claim as written. An effect inside the spread "
                "of its own generator is not evidence of anything, and the manuscript "
                "must either report it with this uncertainty attached or withdraw it.",
                "",
            ]
        else:
            lines += [
                "The claim survives, and this is the measurement that lets the manuscript "
                "say so rather than hope so.",
                "",
            ]

    (TABLES / f"{args.tag}.md").write_text("\n".join(lines))
    print(deltas.round(4).to_string())
    print()
    print(summary.to_string(index=False))
    print(f"\nwrote -> {TABLES / args.tag}.{{csv,md}}")


if __name__ == "__main__":
    main()
