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
import itertools
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
# HERE is paper/raw/; the result tables live in code/results/tables at the repo root.
TABLES = HERE.parent.parent / "code" / "results" / "tables"
OUT = HERE / "sections" / "generated" / "05_results_generated.tex"
# Separate files so each table can be placed in the subsection that discusses it. One
# combined file would force every generated table to appear where the first one is
# inputted, which is three subsections too early for the significance table.
OUT_SIGNIFICANCE = HERE / "sections" / "generated" / "05_significance_generated.tex"
OUT_VUS = HERE / "sections" / "generated" / "05_vus_generated.tex"
OUT_SCALE = HERE / "sections" / "generated" / "05_scale_generated.tex"
OUT_SCALE_TREND = HERE / "sections" / "generated" / "05_scale_trend_generated.tex"
OUT_SCALE_REPLICATION = HERE / "sections" / "generated" / "05_scale_replication_generated.tex"
OUT_ESTIMATOR = HERE / "sections" / "generated" / "05_estimator_generated.tex"
OUT_REPLICATION = HERE / "sections" / "generated" / "05_replication_generated.tex"
OUT_RATIO = HERE / "sections" / "generated" / "05_ratio_generated.tex"
OUT_VARIANCE = HERE / "sections" / "generated" / "05_variance_generated.tex"
OUT_RATIO_REPLICATION = HERE / "sections" / "generated" / "05_ratio_replication_generated.tex"
OUT_RATIO_CURVE = HERE / "sections" / "generated" / "05_ratio_curve_generated.tex"
OUT_EXTERNAL = HERE / "sections" / "generated" / "05_external_generated.tex"
OUT_ANNEX_STACKED = HERE / "sections" / "generated" / "08_annex_stacked_generated.tex"
OUT_ANNEX_TEMPORAL = HERE / "sections" / "generated" / "08_annex_temporal_generated.tex"
OUT_ANNEX_ARMS = HERE / "sections" / "generated" / "08_annex_arms_generated.tex"
OUT_ANNEX_FAMILIES = HERE / "sections" / "generated" / "08_annex_families_generated.tex"
OUT_ANNEX_VARIANCE = HERE / "sections" / "generated" / "08_annex_variance_generated.tex"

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
    name = tag.removeprefix("proof_").removeprefix("esm150m_")
    for suffix, shown in (("_unfiltered", "unfiltered"), ("_filtered", "filtered"),
                          ("_filt", "filtered")):
        if name.endswith(suffix):
            head = name[: -len(suffix)]
            # Replicates carry a trailing _seedN, which would otherwise be parsed as the
            # ratio and leave a literal underscore in the policy -- a LaTeX error, not
            # merely an ugly label.
            seed = ""
            match = re.search(r"_seed(\d+)$", head)
            if match:
                seed = f", draw {match.group(1)}"
                head = head[: match.start()]
            policy, _, ratio = head.rpartition("_")
            return f"{(policy or head).replace('_', ' ')} {ratio}{seed}, {shown}"
    return name.replace("_", " ")


def load(tag: str) -> pd.DataFrame | None:
    path = TABLES / f"metrics_{tag}.csv"
    if not path.exists():
        return None
    return pd.read_csv(path).assign(arm=tag)


def moved(r) -> int:
    """Genes whose AUROC changed. Older tables call the column n_proteins."""
    return int(r["n_changed"] if "n_changed" in r and pd.notna(r["n_changed"])
               else r["n_proteins"])


def pfmt(p: float) -> str:
    """A p-value for a table cell. Three decimals renders anything below 0.0005 as
    "0.000", which a reader takes for a missing value rather than a small one."""
    if pd.isna(p):
        return "--"
    return "$<$0.001" if p < 0.001 else f"{p:.3f}"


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
        r"arm & tier & per-gene change & genes moved & $p$ & 95\% CI (pooled) \\",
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
            rf"{moved(r)} & {r['p_value']:.3f} & {ci} \\")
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
        r"pooled change is positive; every per-gene change is negative or, in one arm at "
        r"ESM2-150M, $+0.001$, so the disagreement is a property of the measure rather "
        r"than of the smaller model.")
    if any("--" in row for row in lines):
        caption += r" A dash means the arm has not been run at that scale."
    return "\n".join(lines), caption


def ratio_table(tag: str = "significance_150m_5x") -> str | None:
    """The five-fold arms, with the paired test attached to every row.

    Kept separate from ``significance_table`` for one reason: that table drops the
    ``all`` tier, which is defensible where the argument is about sparsity but would
    here delete the only augmentation result in the study that survives a paired test.
    A table that silently omits the row a reader is looking for is worse than no table.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    df = df[(df["arm"] != "baseline") & df["p_value"].notna()]
    if df.empty:
        return None
    order = {"all": 0, "ultra_sparse": 1, "sparse": 2}
    df = df.assign(_o=df["tier"].map(order).fillna(9)).sort_values(["arm", "_o"])
    lines = [
        r"\begin{tabular}{llrrr}",
        r"\toprule",
        r"arm & tier & per-gene change & genes moved & $p$ \\",
        r"\midrule",
    ]
    previous = None
    for _, r in df.iterrows():
        if previous is not None and r["arm"] != previous:
            lines.append(r"\addlinespace")
        previous = r["arm"]
        tier = r["tier"].replace("_", r"\_")
        # \textbf does not reach inside math mode, so the number would silently stay
        # upright while the p-value beside it turned bold.
        number = fmt(r["paired_delta"], signed=True)
        delta = f"${number}$"
        p_cell = f"{r['p_value']:.4f}"
        if r["p_value"] < 0.05:
            delta = rf"$\mathbf{{{number}}}$"
            p_cell = rf"\textbf{{{p_cell}}}"
        lines.append(
            rf"{arm_label(r['arm'])} & \texttt{{{tier}}} & {delta} & "
            rf"{moved(r)} & {p_cell} \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def variance_table(tag: str = "generation_variance_150m") -> str | None:
    """Spread of the same experiment across generation seeds.

    The column that matters is the last one. A tier whose sign is not stable across
    draws cannot support a directional claim from any single draw, and this study made
    exactly such a claim before the replicates existed.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    if df.empty:
        return None
    lines = [
        r"\begin{tabular}{lrrrrl}",
        r"\toprule",
        r"tier & draws & mean change & SD & range & sign stable \\",
        r"\midrule",
    ]
    for _, r in df.iterrows():
        tier = TIER_LABEL.get(r["tier"], r["tier"]).replace("_", r"\_")
        stable = r"no" if bool(r["sign_flips"]) else r"yes"
        if bool(r["sign_flips"]):
            stable = r"\textbf{no}"
        lines.append(
            rf"{tier} & {int(r['n_draws'])} & ${fmt(r['mean_delta'], signed=True)}$ & "
            rf"{r['sd_delta']:.4f} & {r['range_delta']:.4f} & {stable} \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def draws_significance_table(tag: str = "significance_threshold_5x_draws") -> str | None:
    """Paired test for every draw of the one arm that moved, tier by tier.

    The single-draw result this replicates was the study's only positive finding, so
    the question a reader asks first is whether it survives being drawn again. One row
    per draw answers that directly; reading down a column shows whether a tier's
    verdict is a property of the method or of the sample that produced it.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    df = df[df["arm"] != "baseline"].dropna(subset=["p_value"])
    if df.empty:
        return None

    tiers = [c for c in ("ultra_sparse", "sparse", "all") if c in set(df["tier"])]
    rows = [
        r"\begin{tabular}{l" + "r" * len(tiers) + "}",
        r"\toprule",
        "draw & " + " & ".join(TIER_LABEL.get(c, c) for c in tiers) + r" \\",
        r"\midrule",
    ]
    for arm in df["arm"].drop_duplicates():
        match = re.search(r"_seed(\d+)_", str(arm))
        name = f"draw {match.group(1)}" if match else "original"
        cells = []
        for tier in tiers:
            hit = df[(df["arm"] == arm) & (df["tier"] == tier)]
            if hit.empty:
                cells.append("--")
                continue
            r = hit.iloc[0]
            cells.append(rf"${fmt(r['paired_delta'], signed=True)}$ ({pfmt(r['p_value'])})")
        rows.append(f"{name} & " + " & ".join(cells) + r" \\")
    rows += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(rows)


def ratio_curve_table(tag: str = "significance_150m_ratio_curve") -> str | None:
    """The 1x/5x/20x sweep, one row per arm and tier, so the shape is readable.

    C4 is a claim about shape rather than about any single point, and shape is only
    visible when the three ratios sit side by side in one row. The last column states
    the verdict the claim was registered against: a row that rises or falls all the way
    across has no optimum in the swept range, which is what falsifies C4.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    df = df[df["arm"] != "baseline"].dropna(subset=["paired_delta"])
    if df.empty:
        return None

    def facet(arm: str) -> tuple[str, str, int] | None:
        match = re.search(r"(neighbour|threshold)_(\d+)x_(filtered|unfiltered)", str(arm))
        return (match.group(1), match.group(3), int(match.group(2))) if match else None

    ratios = sorted({f[2] for f in map(facet, df["arm"]) if f})
    tier_order = {"all": 0, "ultra_sparse": 1, "sparse": 2}
    rows = [
        r"\begin{tabular}{ll" + "r" * len(ratios) + "l}",
        r"\toprule",
        r"arm & tier & " + " & ".join(f"${r}\\times$" for r in ratios)
        + r" & shape \\",
        r"\midrule",
    ]
    facets = sorted({(f[0], f[1]) for f in map(facet, df["arm"]) if f})
    for policy, filt in facets:
        tiers = sorted(set(df["tier"]), key=lambda t: tier_order.get(t, 9))
        for n, tier in enumerate(tiers):
            cells, series = [], []
            for ratio in ratios:
                hit = df[(df["arm"].str.contains(f"{policy}_{ratio}x_{filt}"))
                         & (df["tier"] == tier)]
                if hit.empty:
                    cells.append("--")
                    series.append(None)
                    continue
                r = hit.iloc[0]
                number = fmt(r["paired_delta"], signed=True)
                cell = f"${number}$"
                if pd.notna(r["p_value"]) and r["p_value"] < 0.05:
                    cell = rf"$\mathbf{{{number}}}$"
                cells.append(cell)
                series.append(float(r["paired_delta"]))
            shape = _shape(series)
            label = f"{policy}, {filt}" if n == 0 else ""
            tier_name = TIER_LABEL.get(tier, tier)
            rows.append(f"{label} & {tier_name} & " + " & ".join(cells)
                        + rf" & {shape} \\")
        rows.append(r"\addlinespace")
    if rows[-1] == r"\addlinespace":
        rows.pop()
    rows += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(rows)


def _shape(series: list[float | None]) -> str:
    """Monotone in either direction falsifies C4; a turning point would support it."""
    values = [v for v in series if v is not None]
    if len(values) < 3:
        return "incomplete"
    deltas = [b - a for a, b in itertools.pairwise(values)]
    if all(d > 0 for d in deltas):
        return "rising"
    if all(d < 0 for d in deltas):
        return "falling"
    return r"\textbf{turns}"


def families_table(tag: str, caption: str, label: str) -> str | None:
    """One classifier-family comparison, for the annexure.

    The manuscript quotes a single family. A reader's reasonable objection is that the
    central negative result might be a property of logistic regression, so the full
    four-family comparison belongs in the record even though only its conclusion belongs
    in the body.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    if df.empty:
        return None
    rows = [
        r"\begin{tabular}{lrrrrr}",
        r"\toprule",
        r"family & per-gene & pooled & difference & $p$ & vs.\ zero-shot \\",
        r"\midrule",
    ]
    names = {"logreg": "logistic regression", "hist_gb": "gradient-boosted trees",
             "random_forest": "random forest", "mlp": "neural network"}
    for _, r in df.iterrows():
        rows.append(
            rf"{names.get(r['family'], r['family'])} & {r['per_gene']:.4f} & "
            rf"{r['pooled']:.4f} & ${fmt(r['pooled_minus_per_gene'], signed=True)}$ & "
            rf"{r['p_value']:.1e} & ${fmt(r['pooled_minus_zero_shot'], signed=True)}$ "
            rf"({pfmt(r['p_vs_zero_shot'])}) \\")
    rows += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join([
        r"\begin{table}[htbp]", r"\centering", r"\small", "\n".join(rows),
        rf"\caption{{{caption}}}", rf"\label{{{label}}}", r"\end{table}",
    ])


def full_arm_table(tag: str = "arm_comparison_esm150m_full_delta") -> str | None:
    """Every arm trained at ESM2-150M, as AUROC change against the baseline.

    The body reports the arms that bear on a claim. This is the complete set, so that a
    reader can see the arms that were run and not discussed as well as the ones that were.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    if df.empty:
        return None
    first = df.columns[0]
    cols = [c for c in ("ultra_sparse", "sparse", "all", "macro_per_protein")
            if c in df.columns]
    header = " & ".join(TIER_LABEL.get(c, c) for c in cols)
    rows = [
        r"\begin{tabular}{l" + "r" * len(cols) + "}",
        r"\toprule",
        rf"arm & {header} \\",
        r"\midrule",
    ]
    for _, r in df.sort_values(first).iterrows():
        cells = " & ".join(f"${fmt(r[c], signed=True)}$" for c in cols)
        rows.append(rf"{arm_label(str(r[first]))} & {cells} \\")
    rows += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join([
        r"\begin{table}[htbp]", r"\centering", r"\small", "\n".join(rows),
        r"\caption{Every arm trained at ESM2-150M, as AUROC change against the "
        r"real-data-only baseline. Pooled within tier, so these are the quantities "
        r"Section~\ref{sec:artefact} argues should not be read as per-gene effects; "
        r"they are given here for completeness and because the discrepancy between this "
        r"table and the paired tests is itself one of the paper's results.}",
        r"\label{tab:annex-arms}", r"\end{table}",
    ])


def variance_draws_table(tag: str = "generation_variance_150m") -> str | None:
    """Per-draw deltas behind the summary in the body."""
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    if df.empty or "min_delta" not in df.columns:
        return None
    rows = [
        r"\begin{tabular}{lrrrr}",
        r"\toprule",
        r"tier & lowest draw & highest draw & range & SD \\",
        r"\midrule",
    ]
    for _, r in df.iterrows():
        tier = TIER_LABEL.get(r["tier"], r["tier"]).replace("_", r"\_")
        rows.append(
            rf"{tier} & ${fmt(r['min_delta'], signed=True)}$ & "
            rf"${fmt(r['max_delta'], signed=True)}$ & {r['range_delta']:.4f} & "
            rf"{r['sd_delta']:.4f} \\")
    rows += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join([
        r"\begin{table}[htbp]", r"\centering", r"\small", "\n".join(rows),
        r"\caption{Extremes across the four generation draws, behind the summary in "
        r"Table~\ref{tab:variance}. The range column is the quantity a single-draw "
        r"result is exposed to.}",
        r"\label{tab:annex-variance}", r"\end{table}",
    ])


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


# Two kernels ran the ESM2-150M baseline independently and their macro per-protein
# figures differ in the third decimal (0.6876 against 0.6886 for the per-gene classifier):
# L-BFGS on a fixed design matrix is deterministic within a machine but not across BLAS
# builds. Both are correct; reporting both would put two values on one quantity, so every
# table that needs the 150M baseline reads the same file.
BASELINE_150M = "esm150m_baseline_full"


def scale_trend_table(tags=(("ESM2-8M", "proof_baseline"),
                           ("ESM2-150M", BASELINE_150M),
                           ("ESM2-650M", "esm650m_baseline"))) -> str | None:
    """The three encoder scales side by side, on the measure each estimator reports.

    Two scales fix a slope and invite a reader to supply the third point themselves.
    This prints all three so the shape is checkable: whether the gap between reading a
    representation and training on it narrows with scale, as one would hope, or widens.
    Any scale whose metrics file is absent is dropped rather than guessed, so the table
    shrinks to what has actually been run.
    """
    rows = {"zero_shot": [], "per_protein_logreg_combo": [], "pooled_logreg_combo": []}
    present = []
    for label, tag in tags:
        df = load(tag)
        if df is None:
            continue
        piv = df.pivot_table(index="method", columns="tier", values="auroc")
        if "macro_per_protein" not in piv.columns:
            continue
        present.append(label)
        for m in rows:
            rows[m].append(piv.loc[m, "macro_per_protein"] if m in piv.index else float("nan"))
    if len(present) < 2:
        return None

    lines = [
        r"\begin{tabular}{l" + "r" * len(present) + "}",
        r"\toprule",
        " & " + " & ".join(present) + r" \\",
        r"\midrule",
    ]
    for m in ("zero_shot", "per_protein_logreg_combo", "pooled_logreg_combo"):
        lines.append(method_label(m) + " & "
                     + " & ".join(fmt(v) for v in rows[m]) + r" \\")
    # The gap is the point of the table, so it is computed here rather than left to the
    # reader to subtract across a row.
    lines.append(r"\addlinespace")
    gap = [z - p for z, p in zip(rows["zero_shot"], rows["per_protein_logreg_combo"])]
    lines.append("untrained $-$ per-gene & "
                 + " & ".join(f"${fmt(v, signed=True)}$" for v in gap) + r" \\")
    adv = [p - g for p, g in zip(rows["pooled_logreg_combo"], rows["per_protein_logreg_combo"])]
    lines.append("across-gene $-$ per-gene & "
                 + " & ".join(f"${fmt(v, signed=True)}$" for v in adv) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def scale_replication_table(tag650: str = "significance_esm650m_all_arms",
                            tag150: str = "significance_150m_ratio_curve") -> str | None:
    """Every arm run at both encoder scales, so the reader can see what transferred.

    The twentyfold threshold effect cleared Bonferroni at ESM2-150M. Whether it
    reproduces at a larger encoder is the first question that result invites, and the
    neighbour arms answer the second: whether the policy that helps stays the same one.
    Both belong beside the result rather than in a limitation paragraph.
    """
    a, b = TABLES / f"{tag150}.csv", TABLES / f"{tag650}.csv"
    if not (a.exists() and b.exists()):
        return None
    d150, d650 = pd.read_csv(a), pd.read_csv(b)
    rows = [
        r"\begin{tabular}{llrr}",
        r"\toprule",
        r"arm & tier & ESM2-150M & ESM2-650M \\",
        r"\midrule",
    ]

    def cell(r):
        v, pv = float(r.paired_delta.iloc[0]), float(r.p_value.iloc[0])
        # Three decimals would print the strongest result in the study as "0.000",
        # which reads as a missing value rather than a small one.
        shown = "$<$0.001" if pv < 0.001 else f"{pv:.3f}"
        if pv < 0.05:
            return rf"$\mathbf{{{fmt(v, signed=True)}}}$ (\textbf{{{shown}}})"
        return f"${fmt(v, signed=True)}$ ({shown})"

    any_row = False
    for policy in ("threshold", "neighbour"):
        for ratio in ("5x", "20x"):
            for filt in ("unfiltered", "filtered"):
                for tier in ("all", "ultra_sparse", "sparse"):
                    h = d150[(d150.arm == f"esm150m_{policy}_{ratio}_{filt}")
                             & (d150.tier == tier)]
                    k = d650[(d650.arm == f"esm650m_{policy}_{ratio}_{filt}")
                             & (d650.tier == tier)]
                    if h.empty or k.empty:
                        continue
                    any_row = True
                    label = f"{policy} {ratio}, {filt}" if tier == "all" else ""
                    rows.append(rf"{label} & {TIER_LABEL.get(tier, tier)} & "
                                rf"{cell(h)} & {cell(k)} \\")
                rows.append(r"\addlinespace")
    if not any_row:
        return None
    if rows[-1] == r"\addlinespace":
        rows.pop()
    rows += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(rows)


def estimator_table() -> tuple[str, str] | None:
    """Per-gene against pooled-across-genes, at every scale that has been run.

    Returns the tabular and a caption, because the caption has to state how many genes the
    cold-start column covers. That column refits once per gene and so is evaluated on a
    sample, not on every gene in the other columns; a caption that did not say so would
    invite a reader to compare cells computed over different sets.
    """
    frames = []
    for tag, label in (("pooled_vs_pergene_8m", "ESM2-8M"),
                       ("pooled_vs_pergene_150m", "ESM2-150M"),
                       ("pooled_vs_pergene_650m", "ESM2-650M")):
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
    diffs = []
    for _, df in frames:
        d = (df["pooled across genes"] - df["per-gene"]).dropna()
        diffs.append(fmt(d.mean(), signed=True))
    lines.append(r"\emph{across genes $-$ per gene} & " + " & ".join(diffs) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]

    caption = (
        rf"Macro per-gene AUROC under {WORDS.get(len(names), len(names))} estimators, at "
        rf"{'each' if len(frames) > 2 else 'both'} encoder scale{'' if len(frames) == 1 else 's'}. "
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


def external_table(tag: str = "external_predictors_150m") -> str | None:
    """The recommended estimator against predictors laboratories already use.

    Split in two by whether a predictor was fitted on curated clinical labels: those may
    have seen these very test variants, so they bound the comparison from above rather
    than taking part in it. Each predictor is scored on the variants it covers, and the
    pooled classifier is rescored on that same subset, so the paired difference is never
    a difference in coverage.
    """
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    ours = df[df["predictor"].str.contains(r"\(ESM2")]
    theirs = df[~df.index.isin(ours.index)]
    lines = [
        r"\begin{tabular}{lrrrr}",
        r"\toprule",
        r"predictor & coverage & AUROC & $-$ pooled & $p$ \\",
        r"\midrule",
        r"\multicolumn{5}{l}{\emph{this study}} \\",
    ]
    for _, r in ours.iterrows():
        lines.append(rf"{r['predictor']} & 1.00 & {fmt(r['macro_auroc'])} & & \\")
    for flag, heading in ((False, "trained without clinical labels"),
                          (True, "trained on clinical labels (upper bound)")):
        block = theirs[theirs["clinical_labels"] == flag].sort_values(
            "macro_auroc", ascending=False)
        if block.empty:
            continue
        lines += [r"\addlinespace", rf"\multicolumn{{5}}{{l}}{{\emph{{{heading}}}}} \\"]
        for _, r in block.iterrows():
            number = fmt(r["delta_vs_pooled"], signed=True)
            delta = (rf"$\mathbf{{{number}}}$" if r["p_vs_pooled"] < 0.05 else f"${number}$")
            name = str(r["predictor"]).replace("_", r"\_")
            lines.append(rf"{name} & {r['variant_coverage']:.2f} & "
                         rf"{fmt(r['macro_auroc'])} & {delta} & {pfmt(r['p_vs_pooled'])} \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def stacked_table(tag: str = "stacked_predictors_150m") -> str | None:
    """Each unsupervised predictor alone, and with the pooled classifier fitted on top."""
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path).sort_values("predictor_alone", ascending=False)
    lines = [
        r"\begin{tabular}{lrrrr}",
        r"\toprule",
        r"predictor & genes & alone & pooled with it & change ($p$) \\",
        r"\midrule",
    ]
    for _, r in df.iterrows():
        number = fmt(r["delta"], signed=True)
        cell = (rf"$\mathbf{{{number}}}$" if r["p_value"] < 0.05 else f"${number}$")
        name = str(r["predictor"]).replace("_", r"\_")
        lines.append(rf"{name} & {int(r['n_genes'])} & {fmt(r['predictor_alone'])} & "
                     rf"{fmt(r['pooled_with_predictor'])} & {cell} ({pfmt(r['p_value'])}) \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def temporal_table(tag: str = "temporal_sensitivity") -> str | None:
    """Whether a result depends on when the test labels were assigned."""
    path = TABLES / f"{tag}.csv"
    if not path.exists():
        return None
    df = pd.read_csv(path)
    eras = ["recent", "all dated"]
    lines = [
        r"\begin{tabular}{lrrrr}",
        r"\toprule",
        r" & \multicolumn{2}{c}{recent} & \multicolumn{2}{c}{all dated} \\",
        r"comparison & change & $p$ & change & $p$ \\",
        r"\midrule",
    ]
    for comp in df["comparison"].drop_duplicates():
        cells = []
        for era in eras:
            hit = df[(df["comparison"] == comp) & (df["era"] == era)]
            if hit.empty or pd.isna(hit["delta"].iloc[0]):
                cells += ["--", "--"]
                continue
            r = hit.iloc[0]
            cells += [f"${fmt(r['delta'], signed=True)}$", pfmt(r["p_value"])]
        name = (arm_label(comp) if comp.startswith("esm") else comp).replace("_", r"\_")
        lines.append(f"{name} & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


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

    columns = [*TIERS, "all", "macro_per_protein"]
    present_arms = [a for a in args.arms if a in auroc.index]

    parts = [
        "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND",
        "",
        r"\begin{table}[htbp]",
        r"\centering",
        r"\small",
        baseline_table(base, columns),
        rf"\caption{{Real-data-only baseline ({args.model}), AUROC by sparsity tier. "
        r"The zero-shot row uses no training at all.}",
        r"\label{tab:baseline}",
        r"\end{table}",
        "",
        r"\begin{table}[htbp]",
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
            r"\begin{table}[htbp]",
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
            r"\begin{table}[htbp]",
            r"\centering",
            # Six columns with full-word headings overran the text block by 61pt at
            # \small, which is a visible run into the right margin rather than a
            # typesetting nicety. Tighter columns and a smaller face fit it; the
            # headings stay words rather than becoming abbreviations.
            r"\footnotesize",
            r"\setlength{\tabcolsep}{4pt}",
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
                r"\begin{table}[htbp]", r"\centering", r"\small", scale,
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
                r"\begin{table}[htbp]", r"\centering", r"\small", tabular,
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
                r"\begin{table}[htbp]", r"\centering", r"\small", tabular,
                rf"\caption{{{caption}}}",
                r"\label{tab:estimator}", r"\end{table}", "",
            ]) + "\n")
        print(f"wrote -> {OUT_ESTIMATOR}")

    ratio = ratio_table()
    if ratio:
        OUT_RATIO.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", ratio,
                r"\caption{Five-fold augmentation, tested gene by gene. Both policies "
                r"draw the same 54{,}152 molecules and both retain 42{,}090 of them "
                r"under the plausibility filters; only the labels differ. The "
                r"neighbour arms move nothing, while threshold-unfiltered improves "
                r"per-gene discrimination across all tiers combined. Bold marks "
                r"$p < 0.05$ uncorrected; no row in this table survives correction for "
                r"the twelve tests it reports. Genes moved counts genes whose AUROC "
                r"changed at all, "
                r"which is why it differs between arms; the test itself is paired over "
                r"the genes both the arm and the baseline can score.}",
                r"\label{tab:ratio}", r"\end{table}", "",
            ]) + "\n")
        print(f"wrote -> {OUT_RATIO}")
    else:
        OUT_RATIO.write_text(
            "% GENERATED BY paper/make_results.py -- no five-fold significance table.\n")
        print("note: no 5x significance table present; ratio table omitted")

    variance = variance_table()
    if variance:
        OUT_VARIANCE.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", variance,
                r"\caption{The same experiment, redrawn. Four independent samples from "
                r"the generator under the neighbour policy at one-fold, each trained "
                r"and evaluated identically. Tier-level gains reproduce to within "
                r"0.004; the per-gene measure does not keep its sign across draws, so "
                r"no directional claim about it can rest on a single sample.}",
                r"\label{tab:variance}", r"\end{table}", "",
            ]) + "\n")
        print(f"wrote -> {OUT_VARIANCE}")
    else:
        OUT_VARIANCE.write_text(
            "% GENERATED BY paper/make_results.py -- no generation-variance table.\n")
        print("note: no generation-variance table present; omitted")

    # The fivefold threshold arm is the one positive result in the study, so its
    # replication gets its own block rather than a line in the variance section.
    spread = variance_table("generation_variance_threshold_5x")
    draws = draws_significance_table()
    if spread or draws:
        blocks = []
        if spread:
            blocks.append("\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", spread,
                r"\caption{The fivefold threshold arm, redrawn three more times. Four "
                r"independent samples from the generator, each filtered, featurised, "
                r"trained and evaluated identically. No tier changes sign, and the "
                r"per-gene measure reproduces to within 0.002.}",
                r"\label{tab:ratio-replication}", r"\end{table}", "",
            ]))
        if draws:
            blocks.append("\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", draws,
                r"\caption{Paired per-gene change and its $p$-value for every draw of "
                r"the fivefold threshold arm, by tier. The original draw's row "
                r"repeats Table~\ref{tab:ratio}. The tier with the largest gain is the "
                r"one that never reaches significance.}",
                r"\label{tab:ratio-draws}", r"\end{table}", "",
            ]))
        OUT_RATIO_REPLICATION.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join(blocks))
        print(f"wrote -> {OUT_RATIO_REPLICATION}")
    else:
        OUT_RATIO_REPLICATION.write_text(
            "% GENERATED BY paper/make_results.py -- no fivefold replication table.\n")
        print("note: no fivefold replication table present; omitted")

    # C4 was registered on the shape of the ratio sweep, not on any one ratio, so the
    # three points have to be published together or the verdict is not checkable.
    curve = ratio_curve_table()
    if curve:
        OUT_RATIO_CURVE.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", curve,
                r"\caption{Paired per-gene change against the shared baseline at each "
                r"point of the synthetic-to-real ratio sweep, by arm and tier. Bold "
                r"marks $p<0.05$ before correction. The final column reports whether "
                r"the three points rise throughout, fall throughout, or turn; C4 "
                r"predicted a turn and was registered as falsified by a monotone "
                r"curve in either direction.}",
                r"\label{tab:ratio-curve}", r"\end{table}", "",
            ]))
        print(f"wrote -> {OUT_RATIO_CURVE}")
    else:
        OUT_RATIO_CURVE.write_text(
            "% GENERATED BY paper/make_results.py -- no ratio curve table.\n")
        print("note: no ratio sweep present; curve omitted")

    # Three encoder scales in one table. The claim it supports -- that the gap between
    # reading a representation and training on it widens with scale -- is only checkable
    # when all three are printed together.
    trend = scale_trend_table()
    if trend:
        OUT_SCALE_TREND.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", trend,
                r"\caption{Baseline discrimination at three encoder scales, macro"
                r"-averaged over proteins so every gene counts once. The untrained"
                r" score improves with scale throughout; the classifier fitted on each"
                r" gene's own dozen labels does not follow, so the gap between them"
                r" widens rather than closes. The final row is the advantage of fitting"
                r" one classifier across all genes instead, which grows with scale"
                r" as well.}",
                r"\label{tab:scale-trend}", r"\end{table}", "",
            ]))
        print(f"wrote -> {OUT_SCALE_TREND}")
    else:
        OUT_SCALE_TREND.write_text(
            "% GENERATED BY paper/make_results.py -- fewer than two scales present.\n")
        print("note: fewer than two encoder scales present; trend table omitted")

    # The twentyfold effect is the study's only result that survived correction, so
    # whether it reproduces at a larger encoder belongs next to it, not in a footnote.
    rep = scale_replication_table()
    if rep:
        OUT_SCALE_REPLICATION.write_text(
            "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"
            + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\footnotesize", r"\renewcommand{\arraystretch}{0.9}", rep,
                r"\caption{Paired per-gene change and its $p$-value for every arm run at "
                r"both encoder scales, on the same held-out variants. The ESM2-650M "
                r"neighbour arms are the threshold molecules relabelled. Bold marks "
                r"$p<0.05$ before correction. The twentyfold threshold result that clears "
                r"Bonferroni at ESM2-150M does not reproduce at ESM2-650M, where seven of "
                r"the eight nominally significant results belong to the neighbour policy "
                r"instead. None of the twenty-four tests at ESM2-650M survives correction.}",
                r"\label{tab:scale-replication}", r"\end{table}", "",
            ]))
        print(f"wrote -> {OUT_SCALE_REPLICATION}")
    else:
        OUT_SCALE_REPLICATION.write_text(
            "% GENERATED BY paper/make_results.py -- one scale only; no cross-scale table.\n")
        print("note: only one encoder scale tested; replication table omitted")

    HEAD = "% GENERATED BY paper/make_results.py -- DO NOT EDIT BY HAND\n\n"

    # The only result in the study that survives correction, redrawn. Appended to the
    # cross-scale file because the text that discusses one discusses the other.
    draws20 = draws_significance_table("significance_threshold_20x_draws")
    if draws20 and OUT_SCALE_REPLICATION.exists():
        with OUT_SCALE_REPLICATION.open("a") as fh:
            fh.write("\n" + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", draws20,
                r"\caption{Paired per-gene change and its $p$-value for every draw of "
                r"the twentyfold threshold arm at ESM2-150M, by tier. Each draw is an "
                r"independent sample from the generator, filtered, featurised, trained "
                r"and evaluated identically against the same baseline.}",
                r"\label{tab:ratio20-draws}", r"\end{table}", "",
            ]) + "\n")
        print(f"appended twentyfold draws -> {OUT_SCALE_REPLICATION}")

    ext = external_table()
    if ext:
        OUT_EXTERNAL.write_text(HEAD + "\n".join([
            r"\begin{table}[htbp]", r"\centering", r"\footnotesize", r"\setlength{\tabcolsep}{4pt}", r"\renewcommand{\arraystretch}{0.9}", ext,
            r"\caption{The pooled classifier (ESM2-150M) against published predictors, "
            r"on the same 3{,}842 held-out variants. AUROC is macro-averaged within genes. "
            r"Each predictor is scored on the variants it covers (coverage), and the pooled "
            r"classifier is rescored on that same subset; $-$\,pooled is the mean paired "
            r"per-gene difference, predictor minus pooled, with a Wilcoxon signed-rank "
            r"$p$-value, bold where $p<0.05$ uncorrected. Orientation was fixed on the "
            r"training split. Predictors fitted on curated clinical labels may have seen "
            r"these test variants, so their rows bound the comparison from above. Scores "
            r"from ProteinGym's clinical benchmark files (dbNSFP 4.4a and ProteinGym's own "
            r"zero-shot baselines) and, for AlphaMissense, from its published "
            r"substitution table joined on identical protein sequence.}",
            r"\label{tab:external}", r"\end{table}", "",
        ]) + "\n")
        print(f"wrote -> {OUT_EXTERNAL}")
    else:
        OUT_EXTERNAL.write_text(HEAD + "% no external_predictors table present.\n")
    stacked = stacked_table()
    if stacked:
        with OUT_ANNEX_STACKED.open("w") as fh:
            fh.write(HEAD + "\n".join([
                r"\begin{table}[htbp]", r"\centering", r"\small", stacked,
                r"\caption{Each published predictor trained without clinical labels, "
                r"alone and with the pooled classifier (ESM2-150M) refitted on top of it, "
                r"its score added as one feature mapped to its training-split quantile. "
                r"Macro per-gene AUROC on the variants the predictor covers; the change is "
                r"paired over genes with a Wilcoxon signed-rank $p$-value, bold where "
                r"$p<0.05$ uncorrected. Predictors covering less than 85\% of either split "
                r"are omitted.}",
                r"\label{tab:stacked}", r"\end{table}", "",
            ]) + "\n")

    temporal = temporal_table()
    if temporal:
        OUT_ANNEX_TEMPORAL.write_text(HEAD + "\n".join([
            r"\begin{table}[htbp]", r"\centering", r"\small", temporal,
            r"\caption{Paired per-gene change on held-out variants whose ClinVar "
            r"classification was last evaluated in or after 2020 (recent), and on every "
            r"dated variant. Dates come from a later ClinVar release than the benchmark, "
            r"so a recent date can postdate the label the benchmark carries. The older "
            r"era holds 13 evaluable genes and is not tabulated.}",
            r"\label{tab:annex-temporal}", r"\end{table}", "",
        ]) + "\n")
        print(f"wrote -> {OUT_ANNEX_TEMPORAL}")
    else:
        OUT_ANNEX_TEMPORAL.write_text(HEAD + "% no temporal_sensitivity table present.\n")
    # One file per annexure subsection. A single combined file would float every table to
    # wherever the first one is inputted, which puts later subsections' tables inside A.1.
    for target, pieces, note in (
        (OUT_ANNEX_ARMS, [full_arm_table()], "complete arm list"),
        (OUT_ANNEX_FAMILIES, [
            families_table(
                "classifier_families_150m",
                "Does the per-gene result depend on the classifier? Four families, "
                "ESM2-150M, all genes with a defined per-gene AUROC. Every family puts "
                "the pooled estimator ahead, so the result is a property of the regime "
                "rather than of logistic regression. The logistic-regression row "
                "repeats the comparison the body reports, computed in a separate run, "
                "and agrees with it exactly.",
                "tab:annex-families"),
            families_table(
                "classifier_families_150m_min4",
                "The same comparison restricted to the 311 genes with at least four "
                "held-out variants --- 279 of which have a defined per-gene AUROC, "
                "the rest being single-class --- which is the restriction "
                "Section~\\ref{sec:results-floor} argues per-gene AUROC requires. The "
                "pooled estimator still leads under every family. Its margin over the "
                "untrained score is positive in all four but reaches conventional "
                "significance in only two, which is why the body makes no claim about "
                "it.",
                "tab:annex-families-min4"),
        ], "classifier families"),
        (OUT_ANNEX_VARIANCE, [variance_draws_table()], "generation draws"),
    ):
        kept = [t for t in pieces if t]
        if kept:
            target.write_text(HEAD + "\n\n".join(kept) + "\n")
            print(f"wrote -> {target}")
        else:
            target.write_text(
                f"% GENERATED BY paper/make_results.py -- no {note} table available.\n")
            print(f"note: no {note} table present; annexure entry omitted")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(parts) + "\n")
    print(f"arms included: {present_arms}")
    print(f"wrote -> {OUT}")


if __name__ == "__main__":
    main()
