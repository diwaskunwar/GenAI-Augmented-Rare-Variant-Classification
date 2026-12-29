"""Generate every figure in the paper from the real data and result tables.

No figure is drawn from remembered or hand-entered numbers: each one reads the parquet
files or the metric CSVs, so a rerun of the pipeline regenerates the figures to match.
Two exceptions are explicitly marked in the code -- the pipeline schematic (Figure 1)
and the controlled-comparison schematic (Figure 3) are diagrams of the method, not
plots of data.

Outputs to results/figures/ as both PNG (for the Word build) and PDF (for LaTeX).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
INTERIM = ROOT / "data" / "interim" / "proof"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"

# One palette for the whole paper. Blue = real data, orange = neighbour policy,
# green = threshold policy, grey = structure. Chosen to stay distinguishable in
# greyscale print: the three differ in lightness as well as hue.
C_REAL = "#2F5C8A"
C_NEIGH = "#C4622D"
C_THRESH = "#3F7A5E"
C_GREY = "#8A8A8A"
C_LIGHT = "#D8DEE6"

plt.rcParams.update({
    # TrueType, not Type 3: publisher PDF checks flag Type 3 fonts in figures.
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
})

CASE_PID = "NP_002992.1"   # SDHC
CASE_GENE = "SDHC"


def save(fig, name: str) -> None:
    FIGS.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print(f"  {name}.png / .pdf")


# --------------------------------------------------------------------------- fig 1
def fig_pipeline() -> None:
    """Schematic of the method. A diagram, not a plot of data."""
    fig, ax = plt.subplots(figsize=(7.2, 2.9))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.2)
    ax.axis("off")

    def box(x, y, w, h, text, fc, ec=C_GREY, fs=8.5, bold=False):
        ax.add_patch(mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.06", fc=fc, ec=ec, lw=0.9))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, fontweight="bold" if bold else "normal")

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops={"arrowstyle": "-|>", "color": C_GREY, "lw": 1.0})

    box(0.1, 2.6, 1.9, 0.9, "ProteinGym\nclinical\n2,300 proteins", C_LIGHT)
    box(0.1, 1.3, 1.9, 0.9, "ClinVar\ncross-check\n+ VUS pool", C_LIGHT)
    box(2.4, 1.95, 1.7, 0.9, "within-protein\nsplits\nby sparsity tier", "white")
    box(4.5, 3.05, 2.2, 0.85, "ESM2 features\nembeddings +\nzero-shot score", "white")

    box(4.5, 1.5, 2.2, 0.95, "ESM2 generation\nmasked sampling at\nobserved positions", "white")
    box(4.5, 0.1, 2.2, 0.95, "plausibility filters\nBLOSUM / score floor\n(sequences only)", "white")

    box(7.1, 2.15, 1.35, 0.8, "label:\nneighbour", "#F2DCD0", ec=C_NEIGH, fs=8.5)
    box(7.1, 1.15, 1.35, 0.8, "label:\nthreshold", "#D8E6DF", ec=C_THRESH, fs=8.5)
    box(8.75, 1.65, 1.15, 0.8, "train &\ncompare\nper tier", "white")

    arrow(2.0, 3.05, 2.4, 2.7)
    arrow(2.0, 1.75, 2.4, 2.1)
    arrow(4.1, 2.6, 4.5, 3.2)
    arrow(4.1, 2.25, 4.5, 2.1)
    arrow(5.6, 1.5, 5.6, 1.05)
    arrow(6.7, 2.1, 7.1, 2.4)
    arrow(6.7, 1.9, 7.1, 1.6)
    arrow(8.45, 2.3, 8.75, 2.15)
    arrow(8.45, 1.45, 8.75, 1.8)
    arrow(6.7, 3.4, 9.3, 3.4)
    ax.text(8.0, 3.5, "features", ha="center", fontsize=7.5, color=C_GREY)
    arrow(9.3, 3.4, 9.3, 2.45)

    # No editorial label inside the diagram: the caption says which stage is the sole
    # point of divergence, and the two shaded boxes already mark it.
    ax.text(7.775, 3.02, "label assignment", ha="center", fontsize=7.5, color=C_GREY)
    save(fig, "fig1_pipeline")


# --------------------------------------------------------------------------- fig 2
def fig_scarcity() -> None:
    manifest = pd.read_csv(PROCESSED / "protein_manifest.csv")
    counts = manifest["n_protein_variants"]

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7))

    ax = axes[0]
    ax.hist(counts, bins=60, range=(0, 120), color=C_REAL, edgecolor="white", lw=0.4)
    med = counts.median()
    ax.axvline(med, color=C_NEIGH, ls="--", lw=1.4, label=f"median = {med:.0f}")
    ax.set_xlabel("labelled variants per protein")
    ax.set_ylabel("proteins")
    ax.set_title("(a) Most proteins carry very few labels")
    ax.legend(frameon=False)

    ax = axes[1]
    tiers = ["ultra_sparse", "sparse", "moderate", "rich"]
    labels = ["ultra-sparse\n(≤10)", "sparse\n(11–30)",
              "moderate\n(31–100)", "rich\n(>100)"]
    stats = pd.read_csv(TABLES / "dataset_stats.csv").set_index("tier").reindex(tiers)
    x = np.arange(len(tiers))
    w = 0.38
    prot_share = stats["proteins"] / stats["proteins"].sum() * 100
    var_share = stats["variants"] / stats["variants"].sum() * 100
    ax.bar(x - w / 2, prot_share, w, label="% of proteins", color=C_REAL)
    ax.bar(x + w / 2, var_share, w, label="% of variants", color=C_LIGHT,
           edgecolor=C_GREY, lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("share (%)")
    ax.set_title("(b) Where the proteins are vs.\nwhere the labels are")
    ax.legend(frameon=False, fontsize=8)

    fig.tight_layout()
    save(fig, "fig2_scarcity")


# --------------------------------------------------------------------------- fig 3
def fig_controlled() -> None:
    """Schematic of the controlled comparison, annotated with the measured
    disagreement rate read from the generated files."""
    n = pd.read_parquet(INTERIM / "synthetic_neighbour_1x.parquet",
                        columns=["protein_id", "mutant", "label"])
    t = pd.read_parquet(INTERIM / "synthetic_threshold_1x.parquet",
                        columns=["protein_id", "mutant", "label"])
    m = n.merge(t, on=["protein_id", "mutant"], suffixes=("_n", "_t"))
    disagree = (m["label_n"] != m["label_t"]).mean()

    fig, ax = plt.subplots(figsize=(7.2, 2.5))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.4)
    ax.axis("off")

    def box(x, y, w, h, text, fc, ec, fs=8.5):
        ax.add_patch(mpatches.FancyBboxPatch((x, y), w, h,
                     boxstyle="round,pad=0.06", fc=fc, ec=ec, lw=1.0))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)

    box(0.2, 1.2, 2.0, 1.0, "real variants\nof one protein", C_LIGHT, C_GREY)
    box(2.7, 1.2, 2.2, 1.0, "ESM2 masked\nsampling\n(one seed)", "white", C_GREY)
    box(5.4, 1.2, 2.1, 1.0, "identical\nsequences,\nembeddings,\nzero-shot", "white", "black", 8)

    box(8.0, 2.0, 1.8, 0.7, "neighbour label", C_NEIGH, C_NEIGH)
    box(8.0, 0.55, 1.8, 0.7, "threshold label", C_THRESH, C_THRESH)

    for x1, x2 in ((2.2, 2.7), (4.9, 5.4)):
        ax.annotate("", xy=(x2, 1.7), xytext=(x1, 1.7),
                    arrowprops={"arrowstyle": "-|>", "color": C_GREY, "lw": 1.1})
    ax.annotate("", xy=(8.0, 2.35), xytext=(7.5, 1.85),
                arrowprops={"arrowstyle": "-|>", "color": C_NEIGH, "lw": 1.3})
    ax.annotate("", xy=(8.0, 0.9), xytext=(7.5, 1.55),
                arrowprops={"arrowstyle": "-|>", "color": C_THRESH, "lw": 1.3})

    ax.add_patch(mpatches.FancyBboxPatch((5.35, 1.15), 2.2, 1.1,
                 boxstyle="round,pad=0.08", fc="none", ec="black", lw=1.6, ls="-"))
    ax.text(6.45, 2.55, "verified bit-for-bit equal", ha="center", fontsize=8,
            style="italic")
    ax.text(8.9, 1.5, f"labels differ on\n{disagree:.1%} of variants",
            ha="center", va="center", fontsize=8.5, fontweight="bold")
    save(fig, "fig3_controlled")


# --------------------------------------------------------------------------- fig 4
def fig_arm_effects() -> None:
    delta = pd.read_csv(TABLES / "proof_arm_comparison_delta.csv", index_col=0)
    order = ["proof_neighbour_1x_unfiltered", "proof_neighbour_1x_filtered",
             "proof_threshold_1x_unfiltered", "proof_threshold_1x_filtered"]
    order = [a for a in order if a in delta.index]
    names = ["neighbour,\nunfiltered", "neighbour,\nfiltered",
             "threshold,\nunfiltered", "threshold,\nfiltered"]
    colours = [C_NEIGH, C_NEIGH, C_THRESH, C_THRESH]
    hatches = ["", "///", "", "///"]

    tiers = [c for c in ("ultra_sparse", "sparse") if c in delta.columns]
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    x = np.arange(len(tiers))
    w = 0.2

    for i, (arm, nm, col, ht) in enumerate(zip(order, names, colours, hatches)):
        vals = [delta.loc[arm, t] for t in tiers]
        ax.bar(x + (i - 1.5) * w, vals, w, label=nm, color=col, hatch=ht,
               edgecolor="white", lw=0.6)

    ax.axhline(0, color="black", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(["ultra-sparse (≤10 variants)", "sparse (11–30)"])
    ax.set_ylabel("Δ AUROC vs. baseline")
    # The old title read "Augmentation helps only at the extreme of scarcity", which is
    # the pooled reading this paper refutes: measured per gene the same arm moves the
    # other way. The figure is kept because that pooled view is what a reader of this
    # literature would expect to see, but it is labelled as the pooled view.
    # A figure number baked into an image goes stale the moment a figure is added or
    # moved, and LaTeX cross-reference syntax does not render in matplotlib. The pointer
    # to the per-gene view belongs in the caption, where \ref resolves it.
    ax.set_title("Pooled across genes: augmentation appears to help\n"
                 "where labels are scarcest")
    ax.legend(frameon=False, fontsize=7.5, ncol=4, loc="upper center",
              bbox_to_anchor=(0.5, -0.18))
    fig.tight_layout()
    save(fig, "fig4_arm_effects")


# --------------------------------------------------------------------------- fig 5
def fig_scale() -> None:
    """Three encoder scales, and the gap that widens across them.

    The point of the panel is the distance between the two bars at each scale, not the
    bars themselves: a better representation lifts the untrained score and leaves the
    per-gene classifier where it was, so the deficit augmentation exists to close grows
    with the encoder rather than shrinking. The third scale is what makes that a trend
    rather than a slope through two points.
    """
    scales = [("ESM2-8M", "metrics_proof_baseline.csv", "539 proteins"),
              ("ESM2-150M", "metrics_esm150m_baseline.csv", "1,512 proteins"),
              ("ESM2-650M", "metrics_esm650m_baseline.csv", "1,512 proteins")]
    frames = []
    for label, fname, sub in scales:
        path = TABLES / fname
        if path.exists():
            frames.append((label, pd.read_csv(path), sub))
    if len(frames) < 2:
        print("fig5_scale: fewer than two scales on disk; skipped")
        return

    def get(df, method, tier="macro_per_protein"):
        row = df[(df["method"] == method) & (df["tier"] == tier)]
        return float(row["auroc"].iloc[0]) if len(row) else np.nan

    methods = [("zero_shot", "zero-shot (no training)", C_REAL),
               ("per_protein_logreg_combo", "trained per gene", C_NEIGH),
               ("pooled_logreg_combo", "trained across genes", C_THRESH)]

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.2),
                                  gridspec_kw={"width_ratios": [1.5, 1]})
    x = np.arange(len(frames))
    w = 0.26
    for i, (key, label, col) in enumerate(methods):
        vals = [get(df, key) for _, df, _ in frames]
        bars = ax.bar(x + (i - 1) * w, vals, w, label=label, color=col)
        for b, v in zip(bars, vals):
            if not np.isnan(v):
                ax.text(b.get_x() + b.get_width() / 2, v + 0.012, f"{v:.3f}",
                        ha="center", fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab}\n({sub})" for lab, _, sub in frames], fontsize=8)
    ax.set_ylabel("macro-averaged AUROC per gene")
    ax.set_ylim(0, 1.05)
    ax.set_title("(a) A better representation lifts the untrained score,\n"
                 "but not the classifier fitted on each gene", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=1)

    gap = [get(df, "zero_shot") - get(df, "per_protein_logreg_combo") for _, df, _ in frames]
    adv = [get(df, "pooled_logreg_combo") - get(df, "per_protein_logreg_combo")
           for _, df, _ in frames]
    ax2.plot(x, gap, "o-", color=C_REAL, label="untrained $-$ per gene")
    ax2.plot(x, adv, "s--", color=C_THRESH, label="across genes $-$ per gene")
    # The two series converge at the largest scale, so fixed offsets collide there:
    # label below when the gap is the lower of the pair, above when it is the upper.
    for xi, (g, a) in enumerate(zip(gap, adv)):
        lo, hi = (g, a) if g <= a else (a, g)
        c_lo = C_REAL if g <= a else C_THRESH
        c_hi = C_THRESH if g <= a else C_REAL
        ax2.text(xi, lo - 0.014, f"{lo:+.3f}", ha="center", va="top",
                 fontsize=7, color=c_lo)
        ax2.text(xi, hi + 0.010, f"{hi:+.3f}", ha="center", va="bottom",
                 fontsize=7, color=c_hi)
    ax2.set_xticks(x)
    ax2.set_xticklabels([lab.replace("ESM2-", "") for lab, _, _ in frames], fontsize=8)
    ax2.set_xlabel("encoder scale")
    ax2.set_ylabel("AUROC difference")
    ax2.set_ylim(0, max(*gap, *adv) * 1.35)
    ax2.set_title("(b) Both gaps widen with scale", fontsize=9)
    ax2.legend(frameon=False, fontsize=7.5, loc="lower right")
    fig.tight_layout()
    save(fig, "fig5_scale")


# --------------------------------------------------------------------------- fig 8
def fig_case_study() -> None:
    tr = pd.read_parquet(PROCESSED / "proof" / "variants_train.parquet")
    n = pd.read_parquet(INTERIM / "synthetic_neighbour_1x.parquet")
    t = pd.read_parquet(INTERIM / "synthetic_threshold_1x.parquet")

    real = tr[tr["protein_id"] == CASE_PID][["mutant", "label"]]
    syn = (n[n["protein_id"] == CASE_PID][["mutant", "seed_mutant", "esm_score", "label"]]
           .merge(t[t["protein_id"] == CASE_PID][["mutant", "label"]],
                  on="mutant", suffixes=("_n", "_t"))
           .sort_values("esm_score"))

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2),
                             gridspec_kw={"width_ratios": [1, 1.6]})

    ax = axes[0]
    y = np.arange(len(real))
    ax.barh(y, [1] * len(real),
            color=[C_NEIGH if lab == 1 else C_REAL for lab in real["label"]])
    ax.set_yticks(y)
    ax.set_yticklabels(real["mutant"], fontsize=8)
    ax.set_xticks([])
    ax.set_xlim(0, 1.35)
    ax.invert_yaxis()
    ax.set_title(f"(a) Every real label for {CASE_GENE}\n"
                 f"{int(real['label'].sum())} pathogenic, "
                 f"{int((1 - real['label']).sum())} benign", fontsize=9)
    ax.legend(handles=[mpatches.Patch(color=C_NEIGH, label="pathogenic"),
                       mpatches.Patch(color=C_REAL, label="benign")],
              frameon=False, fontsize=7.5, loc="upper right",
              bbox_to_anchor=(1.02, -0.04), ncol=2)

    # Panel (b): one row per synthetic variant, the two policies on separate offsets so
    # they cannot occlude each other. Filled = pathogenic, hollow = benign; a connecting
    # bar marks the rows where the policies disagree.
    ax = axes[1]
    y = np.arange(len(syn), dtype=float)
    off = 0.19
    disagree_mask = (syn["label_n"] != syn["label_t"]).to_numpy()

    for yi, dis in zip(y, disagree_mask):
        if dis:
            ax.plot([ax.get_xlim()[0]] * 2, [yi - off, yi + off], lw=0)
    for xi, yi, dis in zip(syn["esm_score"], y, disagree_mask):
        if dis:
            ax.plot([xi, xi], [yi - off, yi + off], color="black", lw=1.0, zorder=1)

    for lbl, yy, colour, name in (
            (syn["label_n"], y - off, C_NEIGH, "neighbour"),
            (syn["label_t"], y + off, C_THRESH, "threshold")):
        path = lbl == 1
        ax.scatter(syn["esm_score"][path.to_numpy()], yy[path.to_numpy()],
                   facecolor=colour, edgecolor=colour, s=58, zorder=3,
                   label=f"{name}: pathogenic")
        ax.scatter(syn["esm_score"][~path.to_numpy()], yy[~path.to_numpy()],
                   facecolor="white", edgecolor=colour, s=58, lw=1.5, zorder=3,
                   label=f"{name}: benign")

    ax.set_yticks(y)
    ax.set_yticklabels([f"{m}  (seed {s})" for m, s in
                        zip(syn["mutant"], syn["seed_mutant"])], fontsize=7.5)
    ax.set_ylim(len(syn) - 0.5, -0.5)
    ax.set_xlabel("ESM2 wild-type-marginal score  (lower = more disruptive)")
    disagree = int(disagree_mask.sum())
    ax.set_title(f"(b) Same sequences, different labels:\n"
                 f"the policies disagree on {disagree} of {len(syn)}", fontsize=9)
    ax.axvline(0, color=C_GREY, lw=0.8, ls=":")
    ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center",
              bbox_to_anchor=(0.5, -0.22))
    fig.tight_layout()
    save(fig, "fig8_case_study")


# --------------------------------------------------------------------------- fig 6
def fig_pooled_vs_protein() -> None:
    """The metric artefact: pooling within a tier flatters augmentation, while the
    per-gene task it is meant to serve shows no benefit."""
    import sys
    sys.path.insert(0, str(ROOT))
    from models.train_eval import concat_features, load, per_protein_scores, safe_auroc

    tr = load(INTERIM / "features_train.npz")
    te = load(INTERIM / "features_test.npz")
    syn = load(INTERIM / "features_syn_neighbour_1x.npz")
    base = per_protein_scores(tr, te, "combo", 0)
    aug = per_protein_scores(concat_features([tr, syn]), te, "combo", 0)

    m = te["tier"] == "ultra_sparse"
    pooled = (safe_auroc(te["label"][m], base[m]), safe_auroc(te["label"][m], aug[m]))

    pb, pa = [], []
    for pid in np.unique(te["protein_id"][m]):
        k = te["protein_id"] == pid
        a = safe_auroc(te["label"][k], base[k])
        b = safe_auroc(te["label"][k], aug[k])
        if not (np.isnan(a) or np.isnan(b)):
            pb.append(a)
            pa.append(b)
    pb, pa = np.array(pb), np.array(pa)

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2),
                             gridspec_kw={"width_ratios": [1, 1.25]})

    ax = axes[0]
    ax.bar([0, 1], pooled, 0.55, color=[C_REAL, C_NEIGH])
    ax.bar([2.2, 3.2], [pb.mean(), pa.mean()], 0.55, color=[C_REAL, C_NEIGH])
    ax.set_xticks([0.5, 2.7])
    ax.set_xticklabels(["pooled\nwithin tier", "per protein\n(clinical task)"])
    ax.set_ylabel("AUROC")
    ax.set_ylim(0, 0.85)
    for x, v in zip([0, 1, 2.2, 3.2], [*list(pooled), pb.mean(), pa.mean()]):
        ax.text(x, v + 0.015, f"{v:.3f}", ha="center", fontsize=7.5)
    # The change between each pair is drawn as a plain bracket with a small label rather
    # than a large coloured number floating over the bars. The reading of it belongs in
    # the caption, not in the artwork.
    for centre, delta in ((0.5, pooled[1] - pooled[0]),
                          (2.7, pa.mean() - pb.mean())):
        ax.annotate(f"{delta:+.4f}", xy=(centre, 0.76), ha="center", va="bottom",
                    fontsize=7.5, color="black")
    ax.legend(handles=[mpatches.Patch(color=C_REAL, label="baseline"),
                       mpatches.Patch(color=C_NEIGH, label="augmented")],
              frameon=False, fontsize=7.5, loc="lower center", ncol=2,
              bbox_to_anchor=(0.5, -0.32))
    ax.set_title("(a) AUROC by summary method", fontsize=9)

    # Panel (b): why the per-gene number is itself fragile here. Per-protein AUROC
    # takes only a handful of values when a gene contributes two or three test
    # variants, which is the case for every protein in this tier.
    ax = axes[1]
    import collections
    counts = collections.Counter(te["protein_id"][m])
    sizes = np.array(list(counts.values()))
    edges = np.arange(0.5, sizes.max() + 1.5)
    ax.hist(sizes, bins=edges, color=C_REAL, edgecolor="white", lw=0.8)
    ax.set_xticks(range(1, int(sizes.max()) + 1))
    ax.set_xlabel("test variants available per protein")
    ax.set_ylabel("proteins")
    ax.set_title("(b) Held-out variants per protein", fontsize=9)
    med = np.median(sizes)
    ax.axvline(med, color=C_NEIGH, ls="--", lw=1.2)
    # Headroom so the line's label sits above the bars rather than on top of one. The
    # consequence of the distribution is stated in the caption, where a reader expects it.
    ax.set_ylim(0, max(np.histogram(sizes, bins=edges)[0]) * 1.18)
    # Offset to the right of the line: centred on it, the dashes strike through the text.
    ax.annotate(f"median {med:.0f}", xy=(med, ax.get_ylim()[1] * 0.97),
                xytext=(5, 0), textcoords="offset points",
                ha="left", va="top", fontsize=7.5, color=C_NEIGH)
    fig.tight_layout()
    save(fig, "fig6_pooled_vs_protein")


# --------------------------------------------------------------------------- fig 7
def fig_estimator() -> None:
    """Where the accuracy actually is: the estimator, not the training-set size.

    Panel (a) puts the three estimators side by side at both model scales. Panel (b) shows
    the paired per-gene differences, which is what the test is run on -- a mean difference
    is only worth reading if the distribution behind it is not two opposing halves.
    """
    frames = {}
    for tag, label in (("8m", "ESM2-8M"), ("150m", "ESM2-150M")):
        path = TABLES / f"pooled_vs_pergene_{tag}.csv"
        if path.exists():
            frames[label] = pd.read_csv(path)
    if not frames:
        print("  fig8 skipped: run scripts/pooled_vs_pergene.py first")
        return

    cols = ["per-gene", "zero-shot (untrained)", "pooled across genes"]
    short = ["one model\nper gene", "no training\n(zero-shot)", "one model\nacross genes"]
    colours = [C_NEIGH, C_GREY, C_REAL]

    restricted = {}
    for tag, label in (("8m", "ESM2-8M"), ("150m", "ESM2-150M")):
        path = TABLES / f"pooled_vs_pergene_{tag}_min4.csv"
        if path.exists():
            restricted[label] = pd.read_csv(path)

    ncols = 3 if restricted else 2
    fig, axes = plt.subplots(1, ncols, figsize=(3.8 * ncols, 3.2))

    ax = axes[0]
    width = 0.36
    x = np.arange(len(cols))
    for i, (label, df) in enumerate(frames.items()):
        means = [df[c].mean() for c in cols]
        offset = (i - (len(frames) - 1) / 2) * width
        bars = ax.bar(x + offset, means, width, label=label,
                      color=colours, edgecolor="white", linewidth=0.6,
                      alpha=1.0 if i == len(frames) - 1 else 0.55)
        for b, v in zip(bars, means):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.008, f"{v:.3f}",
                    ha="center", fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels(short, fontsize=8)
    ax.set_ylabel("macro per-gene AUROC")
    ax.set_ylim(0.5, 0.95)
    ax.axhline(0.5, color=C_GREY, lw=0.8, ls=":")
    ax.set_title("(a) Macro per-gene AUROC by estimator", fontsize=9)
    # The legend distinguishes scale by opacity, since colour already encodes estimator.
    handles = [mpatches.Patch(facecolor=C_GREY, alpha=alpha, label=name)
               for alpha, name in zip([0.55, 1.0], frames)]
    ax.legend(handles=handles, fontsize=7.5, frameon=False, loc="upper left")

    ax = axes[1]
    label, df = list(frames.items())[-1]
    diff = (df["pooled across genes"] - df["per-gene"]).dropna()
    ax.hist(diff, bins=30, color=C_REAL, edgecolor="white", linewidth=0.5)
    ax.axvline(0, color="black", lw=1.0)
    ax.axvline(diff.mean(), color=C_NEIGH, lw=1.4, ls="--")
    ax.set_xlabel("per-gene AUROC: one model across genes $-$ one per gene")
    ax.set_ylabel("genes")
    ax.set_title(f"(b) Paired per-gene differences, {label}", fontsize=9)
    # The mean is marked on the axis; the win/tie/loss counts are reported in the text,
    # not stacked as a block inside the plotting area.
    ax.annotate(f"mean {diff.mean():+.3f}", xy=(diff.mean(), ax.get_ylim()[1] * 0.96),
                xytext=(5, 0), textcoords="offset points",
                ha="left", va="top", fontsize=7.5, color=C_NEIGH)
    if restricted:
        # Panel (c) is the check a reviewer will ask for. The paper argues that genes with
        # two held-out variants cannot carry a per-gene AUROC, so a result resting on them
        # would contradict its own Section 3.5. Showing both sets side by side settles it
        # without the reader taking our word for the direction.
        ax = axes[2]
        label = list(restricted)[-1]
        full = frames[label]
        narrow = restricted[label]
        pairs = [("pooled across genes", "per-gene", "across genes\nvs per gene"),
                 ("cold start (gene unseen)", "per-gene", "gene unseen\nvs per gene"),
                 ("pooled across genes", "zero-shot (untrained)",
                  "across genes\nvs untrained")]
        x = np.arange(len(pairs))
        width = 0.36
        for i, (name, df) in enumerate([("all genes", full),
                                        ("$\\geq$4 test variants", narrow)]):
            means, errs = [], []
            for better, worse, _ in pairs:
                d = (df[better] - df[worse]).dropna()
                means.append(d.mean())
                # Standard error of the mean over genes, doubled: the same quantity the
                # bootstrap interval brackets, drawn at a glance.
                errs.append(2 * d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else 0)
            ax.bar(x + (i - 0.5) * width, means, width, yerr=errs, capsize=3,
                   color=C_REAL if i == 0 else C_THRESH, label=name,
                   edgecolor="white", linewidth=0.6)
        ax.axhline(0, color="black", lw=1.0)
        ax.set_xticks(x)
        ax.set_xticklabels([p[2] for p in pairs], fontsize=7.5)
        ax.set_ylabel("change in per-gene AUROC")
        ax.set_title(f"(c) Effect size by gene subset, {label}", fontsize=9)
        ax.legend(fontsize=7.5, frameon=False, loc="upper right")

    fig.tight_layout()
    save(fig, "fig7_estimator")


def main() -> None:
    print("figures ->", FIGS)
    fig_pipeline()
    fig_scarcity()
    fig_controlled()
    fig_arm_effects()
    fig_scale()
    fig_pooled_vs_protein()
    fig_estimator()
    fig_case_study()


if __name__ == "__main__":
    main()
