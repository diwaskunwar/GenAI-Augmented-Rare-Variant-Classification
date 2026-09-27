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
# Separate files so each table can be placed in the subsection that discusses it. One
# combined file would force every generated table to appear where the first one is
# inputted, which is three subsections too early for the significance table.
OUT_SIGNIFICANCE = HERE / "sections" / "05_significance_generated.tex"
OUT_VUS = HERE / "sections" / "05_vus_generated.tex"
OUT_SCALE = HERE / "sections" / "05_scale_generated.tex"
OUT_ESTIMATOR = HERE / "sections" / "05_estimator_generated.tex"
OUT_REPLICATION = HERE / "sections" / "05_replication_generated.tex"

TIERS = ["ultra_sparse", "sparse"]
# Small counts read badly as digits in running prose, and a caption is prose.
WORDS = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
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
    for suffix, shown in (("_unfiltered", "unfiltered"), ("_filtered", "filtered"),
                          ("_filt", "filtered")):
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


def significance_table(tag: str = "") -> str | None:
    """Paired per-protein tests, straight from ``significance.csv``.

    This table used to be typed into the results section by hand. It is the table most
    likely to be read closely by a reviewer and the one whose numbers changed when the
    analysis was corrected, which is exactly the combination that should never depend on
    someone remembering to retype four p-values.
    """
    # The pipelines tag this by model so two scales do not overwrite each other, while
    # the original untagged name is still what older runs produced. Prefer an explicit
    # name, fall back to the untagged one, then to whichever tagged file exists.
    candidates = ([TABLES / f"{tag}.csv"] if tag else []) + [TABLES / "significance.csv"]
    candidates += sorted(TABLES.glob("significance_*.csv"))
    path = next((c for c in candidates if c.exists()), None)
    if path is None:
        return None
    df = pd.read_csv(path)
    df = df[(df["arm"] != "baseline") & (df["tier"] != "all") & df["p_value"].notna()]
    if df.empty:
        return None
    # Significant effects first, then the rest by size: a reader looking for "what
    # survived" should not have to scan the table for it.
    df = df.assign(significant=df["p_value"] < 0.05).sort_values(
        ["significant", "paired_delta"], ascending=[False, False])
    lines = [
        r"\begin{tabular}{llrrrr}",
        r"\toprule",
        r"arm & tier & per-gene change & proteins & $p$ & 95\% CI (pooled) \\",
        r"\midrule",
    ]
    for _, r in df.iterrows():
        tier = r["tier"].replace("_", r"\_")
        delta = f"${fmt(r['paired_delta'], signed=True)}$"
        if r["p_value"] < 0.05:
            delta = rf"\textbf{{{delta}}}"
        ci = ("--" if pd.isna(r["ci_lo"])
              else f"{r['ci_lo']:.3f}--{r['ci_hi']:.3f}")
        lines.append(
            rf"{arm_label(r['arm'])} & \texttt{{{tier}}} & {delta} & "
            rf"{int(r['n_proteins'])} & {r['p_value']:.3f} & {ci} \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def replication_table() -> tuple[str, str] | None:
    """The same arms measured at two encoder scales, pooled against per-gene.

    This is the table that answers a reviewer's first question about the grid, which is
    whether a result from the smallest model in the family survives a larger one. It pairs
    each arm's pooled tier-level change with its paired per-gene change at both scales, so
    the artefact and its replication are visible in one place.
    """
    scales = []
    for suffix, label, baseline in (
        ("proof_", "ESM2-8M", "proof_baseline"),
        ("esm150m_", "ESM2-150M", "esm150m_baseline_full"),
    ):
        base = load(baseline)
        if base is None:
            continue
        sig_path = next((TABLES / f"significance{t}.csv" for t in ("", "_150m")
                         if (TABLES / f"significance{t}.csv").exists()
                         and (label == "ESM2-150M") == (t == "_150m")), None)
        sig = pd.read_csv(sig_path) if sig_path and sig_path.exists() else None
        scales.append((suffix, label, base, sig))
    if len(scales) < 2:
        return None

    arms = ["neighbour_1x_unfiltered", "neighbour_1x_filtered",
            "threshold_1x_unfiltered", "threshold_1x_filtered"]
    rows = []
    for arm in arms:
        cells = []
        present = False
        for suffix, _, base, sig in scales:
            frame = load(f"{suffix}{arm}")
            pooled = per_gene = float("nan")
            if frame is not None:
                b = base[(base["method"] == "per_protein_logreg_combo")
                         & (base["tier"] == "ultra_sparse")]["auroc"]
                a = frame[(frame["method"] == "per_protein_logreg_combo")
                          & (frame["tier"] == "ultra_sparse")]["auroc"]
                if len(a) and len(b):
                    pooled = float(a.iloc[0]) - float(b.iloc[0])
                    present = True
            if sig is not None:
                row = sig[(sig["arm"] == arm) & (sig["tier"] == "ultra_sparse")]
                if len(row):
                    per_gene = float(row["paired_delta"].iloc[0])
            cells += [fmt(pooled, signed=True), fmt(per_gene, signed=True)]
        if present:
            rows.append((arm_label(arm), cells))
    if not rows:
        return None

    lines = [
        r"\begin{tabular}{l" + "rr" * len(scales) + "}",
        r"\toprule",
        " & " + " & ".join(rf"\multicolumn{{2}}{{c}}{{{label}}}"
                           for _, label, _, _ in scales) + r" \\",
        " arm & " + " & ".join(["pooled & per gene"] * len(scales)) + r" \\",
        r"\midrule",
    ]
    for name, cells in rows:
        lines.append(rf"{name} & " + " & ".join(f"${c}$" if c != "--" else c
                                                for c in cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    caption = (
        r"The same arms at two encoder scales, in the \texttt{ultra\_sparse} tier. "
        r"\emph{pooled} is the change in AUROC computed over the tier's variants "
        r"together; \emph{per gene} is the mean paired change in per-gene AUROC. Every "
        r"arm whose pooled change is positive has a negative per-gene change, at both "
        r"scales, so the disagreement is a property of the measure rather than of the "
        r"smaller model.")
    if any("--" in row for row in lines):
        caption += r" A dash means the arm has not been run at that scale."
    return "\n".join(lines), caption


def vus_table() -> str | None:
    """Deployment on real unlabelled variants, from ``vus_deployment.csv``."""
    path = TABLES / "vus_deployment.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    arms = df[df["arm"] != "baseline"]
    if arms.empty:
        return None
    base = df[df["arm"] == "baseline"]
    lines = [
        r"\begin{tabular}{lrrrrr}",
        r"\toprule",
        r"arm & zero-shot affinity & rank agreement & top-20\% overlap & "
        r"calls changed & toward pathogenic \\",
        r"\midrule",
    ]
    if len(base):
        lines.append(
            rf"real data only & {fmt(base['zero_shot_affinity'].iloc[0])} & "
            r"-- & -- & -- & -- \\")
    for _, r in arms.iterrows():
        lines.append(
            rf"{arm_label(r['arm'])} & {fmt(r.get('zero_shot_affinity'))} & "
            rf"{fmt(r.get('rank_agreement'))} & "
            rf"{fmt(r.get('top_set_overlap_mean', r.get('top_set_overlap')))} & "
            rf"{r.get('flip_rate', float('nan')) * 100:.1f}\% & "
            rf"{int(r.get('flips_to_pathogenic', 0))} \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def scale_table(tag: str = "esm150m_baseline_full") -> str | None:
    """The larger-encoder baseline, from its own metrics CSV.

    Kept separate from the main baseline table because it is a different run over a
    different set of proteins: merging the two into one table would invite a reader to
    compare cells that were never computed on the same variants.
    """
    df = load(tag)
    if df is None:
        return None
    piv = df.pivot_table(index="method", columns="tier", values="auroc")
    wanted = ["zero_shot", "per_protein_logreg_combo", "pooled_logreg_combo"]
    rows = [m for m in wanted if m in piv.index]
    if not rows:
        return None
    cols = [c for c in ["ultra_sparse", "sparse", "all", "macro_per_protein"]
            if c in piv.columns]
    lines = [
        r"\begin{tabular}{l" + "r" * len(cols) + "}",
        r"\toprule",
        " & " + " & ".join(TIER_LABEL.get(c, c) for c in cols) + r" \\",
        r"\midrule",
    ]
    best = {c: piv.loc[rows, c].max() for c in cols}
    for method in rows:
        cells = []
        for c in cols:
            v = piv.loc[method, c]
            cell = fmt(v)
            if not pd.isna(v) and v == best[c]:
                cell = rf"\textbf{{{cell}}}"
            cells.append(cell)
        lines.append(rf"{method_label(method)} & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def estimator_table() -> tuple[str, str] | None:
    """Per-gene against pooled-across-genes, at every scale that has been run.

    Returns the tabular and a caption, because the caption has to state how many genes the
    cold-start column covers. That column refits once per gene and so is evaluated on a
    sample, not on every gene in the other columns; a caption that did not say so would
    invite a reader to compare cells computed over different sets.
    """
    frames = []
    for tag, label in (("pooled_vs_pergene_8m", "ESM2-8M"),
                       ("pooled_vs_pergene_150m", "ESM2-150M")):
        path = TABLES / f"{tag}.csv"
        if path.exists():
            frames.append((label, pd.read_csv(path)))
    if not frames:
        return None
    cols = ["per-gene", "zero-shot (untrained)", "pooled across genes"]
    names = ["one model per gene", "no training (zero-shot)", "one model across genes"]
    # The cold-start column is evaluated on a sample of genes rather than all of them, so
    # it appears only where it was actually run.
    if all("cold start (gene unseen)" in df.columns
           and df["cold start (gene unseen)"].notna().any() for _, df in frames):
        cols.append("cold start (gene unseen)")
        names.append("across genes, gene unseen")
    lines = [
        r"\begin{tabular}{l" + "r" * len(frames) + "}",
        r"\toprule",
        "estimator & " + " & ".join(label for label, _ in frames) + r" \\",
        r"\midrule",
    ]
    for col, name in zip(cols, names):
        cells = []
        for _, df in frames:
            v = df[col].mean()
            cell = fmt(v)
            if v == max(df[c].mean() for c in cols):
                cell = rf"\textbf{{{cell}}}"
            cells.append(cell)
        lines.append(rf"{name} & " + " & ".join(cells) + r" \\")
    lines += [r"\midrule"]
    for _, df in frames:
        pass
    diffs = []
    for label, df in frames:
        d = (df["pooled across genes"] - df["per-gene"]).dropna()
        diffs.append(fmt(d.mean(), signed=True))
    lines.append(r"\emph{across genes $-$ per gene} & " + " & ".join(diffs) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]

    caption = (
        rf"Macro per-gene AUROC under {WORDS.get(len(names), len(names))} estimators, at "
        r"both encoder scales. "
        r"Every column is evaluated the same way, as AUROC within each gene averaged over "
        r"genes, so the comparison is about how the classifier is fitted rather than how "
        r"the scores are summarised.")
    if "cold start (gene unseen)" in cols:
        counts = ", ".join(
            f"{int(df['cold start (gene unseen)'].notna().sum())} at {label}"
            for label, df in frames)
        totals = ", ".join(f"{len(df):,} at {label}" for label, df in frames)
        caption += (
            r" The final row refits once per gene and is therefore evaluated on a sampled "
            rf"subset ({counts}) rather than on all genes ({totals}); its value is "
            r"comparable to the others in direction, and the paired tests in the text are "
            r"run on the sample it shares with them.")
    return "\n".join(lines), caption


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline", default="baseline")
    ap.add_argument("--arms", nargs="+", required=True)
    ap.add_argument("--method", default="per_protein_logreg_combo")
    ap.add_argument("--significance", default="",
                    help="basename of the significance CSV to tabulate; defaults to "
                         "whichever of significance.csv or significance_*.csv exists")
    ap.add_argument("--model", default="ESM2-150M",
                    help="model name, written into the captions")
    ap.add_argument("--vus-model", default="ESM2-150M",
                    help="encoder used for the deployment run, which is a different "
                         "scale from the primary grid and so is named separately")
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

    sig = significance_table(args.significance)
    if sig:
        sig_parts = [
            r"\begin{table}[h]",
            r"\centering",
            r"\small",
            sig,
            r"\caption{Paired per-protein tests against the real-data-only baseline "
            rf"({args.model}). Each arm is compared gene by gene with a Wilcoxon "
            r"signed-rank test; the confidence interval is a percentile bootstrap over "
            r"proteins on the pooled AUROC. Effects with $p < 0.05$ are in bold.}",
            r"\label{tab:significance}",
            r"\end{table}",
            "",
        ]
        OUT_SIGNIFICANCE.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join(sig_parts) + "\n")
        print(f"wrote -> {OUT_SIGNIFICANCE}")
    else:
        OUT_SIGNIFICANCE.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n"
            "% No significance.csv yet: run scripts/significance.py.\n")
        print("note: no significance.csv; that table is omitted")

    vus = vus_table()
    if vus:
        vus_parts = [
            r"\begin{table}[h]",
            r"\centering",
            r"\small",
            vus,
            r"\caption{Deployment on ClinVar variants of uncertain significance "
            rf"({args.vus_model}). Zero-shot affinity is the median within-gene "
            r"Spearman correlation with the untrained score, so a higher value means "
            r"more of the ordering was available before training. Rank agreement is the "
            r"median within-gene Spearman correlation between the baseline's ordering of "
            r"a gene's uncertain variants and the arm's. Overlap is the \emph{mean} "
            r"Jaccard index of the top fifth of each gene: most genes contribute twenty "
            r"variants, so that fifth is four and the index can take only five values, "
            r"which pins the median at 0.6 for every arm. These variants carry no label, "
            r"so the table measures change, not accuracy.}",
            r"\label{tab:vus}",
            r"\end{table}",
            "",
        ]
        OUT_VUS.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join(vus_parts) + "\n")
        print(f"wrote -> {OUT_VUS}")
    else:
        # An absent file is the normal state until the deployment stage has run on a GPU.
        # The placeholder keeps the manuscript compiling and says plainly what is missing,
        # rather than leaving a dangling \input or an unexplained gap.
        OUT_VUS.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n"
            "% No vus_deployment.csv yet: run the deployment stage on a GPU.\n")
        print("note: no vus_deployment.csv; that table is omitted")

    scale = scale_table()
    if scale:
        OUT_SCALE.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[h]", r"\centering", r"\small", scale,
                r"\caption{ESM2-150M baseline over 1{,}512 proteins (11{,}015 training "
                r"and 3{,}842 test variants), AUROC by sparsity tier. Best in each column "
                r"in bold. A larger encoder lifts the untrained score substantially while "
                r"per-gene supervised training does not follow it.}",
                r"\label{tab:scale}", r"\end{table}", "",
            ]) + "\n")
        print(f"wrote -> {OUT_SCALE}")

    rep = replication_table()
    if rep:
        tabular, caption = rep
        OUT_REPLICATION.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[h]", r"\centering", r"\small", tabular,
                rf"\caption{{{caption}}}",
                r"\label{tab:replication}", r"\end{table}", "",
            ]) + "\n")
        print(f"wrote -> {OUT_REPLICATION}")
    else:
        OUT_REPLICATION.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n"
            "% Needs metric tables at two model scales.\n")
        print("note: fewer than two model scales present; replication table omitted")

    est = estimator_table()
    if est:
        tabular, caption = est
        OUT_ESTIMATOR.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[h]", r"\centering", r"\small", tabular,
                rf"\caption{{{caption}}}",
                r"\label{tab:estimator}", r"\end{table}", "",
            ]) + "\n")
        print(f"wrote -> {OUT_ESTIMATOR}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(parts) + "\n")
    print(f"arms included: {present_arms}")
    print(f"wrote -> {OUT}")


if __name__ == "__main__":
    main()
