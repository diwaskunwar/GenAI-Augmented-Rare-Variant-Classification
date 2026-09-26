"""Generate the results section's LaTeX tables directly from the metric CSVs.

Numbers are never retyped into the manuscript. Hand-transcription is one of the easiest
ways to publish a wrong table, and it is entirely avoidable: this reads
``code/results/tables/`` and writes ``sections/05_results_generated.tex``, which the
results section inputs.

Usage
-----
    uv run python ../paper/make_results.py --arms neighbour_1x_unfiltered ...
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "code" / "results" / "tables"
OUT = HERE / "sections" / "05_results_generated.tex"

TIERS = ["ultra_sparse", "sparse"]
TIER_LABEL = {
    "ultra_sparse": "ultra-sparse",
    "sparse": "sparse",
    "moderate": "moderate",
    "rich": "rich",
    "all": "all",
    "macro_per_protein": "macro/protein",
}
METHOD_LABEL = {
    "zero_shot": "zero-shot (untrained)",
    "per_protein_logreg_mut": "per-protein, mutant emb.",
    "per_protein_logreg_delta": "per-protein, delta emb.",
    "per_protein_logreg_combo": "per-protein, combined",
    "pooled_logreg_mut": "pooled, mutant emb.",
    "pooled_logreg_delta": "pooled, delta emb.",
    "pooled_logreg_combo": "pooled, combined",
}


def method_label(tag: str) -> str:
    """Readable method name. The raw identifiers are long monospace strings that break
    mid-word inside a narrow table column."""
    return METHOD_LABEL.get(tag, tag.replace("_", " "))


def arm_label(tag: str) -> str:
    """Human-readable arm name.

    Raw tags like ``proof_neighbour_1x_filtered`` are long monospace strings that wrap
    badly inside a narrow table column; the rendered cell breaks mid-word. The table is
    for a reader, so the policy/ratio/filter facets are spelled out instead.
    """
    name = tag.removeprefix("proof_")
    for suffix, shown in (("_unfiltered", "unfiltered"), ("_filtered", "filtered")):
        if name.endswith(suffix):
            head = name[: -len(suffix)]
            policy, _, ratio = head.rpartition("_")
            return f"{policy or head} {ratio}, {shown}"
    return name.replace("_", " ")


def load(tag: str) -> pd.DataFrame | None:
    path = TABLES / f"metrics_{tag}.csv"
    if not path.exists():
        return None
    return pd.read_csv(path).assign(arm=tag)


def fmt(v: float, signed: bool = False) -> str:
    if pd.isna(v):
        return "--"
    return f"{v:+.4f}" if signed else f"{v:.4f}"


def baseline_table(baseline: pd.DataFrame, columns: list[str]) -> str:
    piv = baseline.pivot_table(index="method", columns="tier", values="auroc")
    cols = [c for c in columns if c in piv.columns]
    lines = [
        r"\begin{tabular}{l" + "r" * len(cols) + "}",
        r"\toprule",
        "method & " + " & ".join(TIER_LABEL.get(c, c) for c in cols) + r" \\",
        r"\midrule",
    ]
    # Order: untrained reference first, then per-protein, then pooled.
    order = [m for m in METHOD_LABEL if m in piv.index] + \
            [m for m in piv.index if m not in METHOD_LABEL]
    for method in order:
        row = piv.loc[method, cols]
        lines.append(rf"{method_label(method)} & "
                     + " & ".join(fmt(v) for v in row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def delta_table(auroc: pd.DataFrame, baseline_tag: str, columns: list[str]) -> str:
    delta = auroc.subtract(auroc.loc[baseline_tag], axis=1).drop(index=baseline_tag)
    cols = [c for c in columns if c in delta.columns]
    lines = [
        r"\begin{tabular}{l" + "r" * len(cols) + "}",
        r"\toprule",
        "arm & " + " & ".join(TIER_LABEL.get(c, c) for c in cols) + r" \\",
        r"\midrule",
    ]
    for arm in delta.index:
        name = arm_label(arm)
        row = delta.loc[arm, cols]
        cells = []
        for v in row:
            cell = fmt(v, signed=True)
            if not pd.isna(v) and abs(v) == delta[cols].abs().to_numpy().max():
                cell = rf"\textbf{{{cell}}}"
            cells.append(cell)
        lines.append(rf"{name} & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline", default="baseline")
    ap.add_argument("--arms", nargs="+", required=True)
    ap.add_argument("--method", default="per_protein_logreg_combo")
    ap.add_argument("--model", default="ESM2-150M",
                    help="model name, written into the captions")
    args = ap.parse_args()

    base = load(args.baseline)
    if base is None:
        raise SystemExit(f"missing {TABLES}/metrics_{args.baseline}.csv")

    frames = [base]
    missing = []
    for tag in args.arms:
        f = load(tag)
        if f is None:
            missing.append(tag)
        else:
            frames.append(f)
    if missing:
        print(f"note: {len(missing)} arm(s) not present and omitted: {missing}")

    everything = pd.concat(frames, ignore_index=True)
    subset = everything[everything["method"] == args.method]
    auroc = subset.pivot_table(index="arm", columns="tier", values="auroc")

    columns = TIERS + ["all", "macro_per_protein"]
    present_arms = [a for a in args.arms if a in auroc.index]

    parts = [
        "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND",
        "",
        r"\begin{table}[h]",
        r"\centering",
        r"\small",
        baseline_table(base, columns),
        rf"\caption{{Real-data-only baseline ({args.model}), AUROC by sparsity tier. "
        r"The zero-shot row uses no training at all.}",
        r"\label{tab:baseline}",
        r"\end{table}",
        "",
        r"\begin{table}[h]",
        r"\centering",
        r"\small",
        delta_table(auroc, args.baseline, columns),
        rf"\caption{{Change in AUROC against the real-data-only baseline "
        rf"({args.method.replace('_', chr(92) + '_')}, {args.model}). "
        r"Largest absolute effect in bold.}",
        r"\label{tab:deltas}",
        r"\end{table}",
        "",
    ]

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(parts) + "\n")
    print(f"arms included: {present_arms}")
    print(f"wrote -> {OUT}")


if __name__ == "__main__":
    main()
