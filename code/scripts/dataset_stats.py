"""Descriptive statistics and figures for the clinical benchmark.

Produces the "how scarce is scarce" evidence the paper's motivation rests on: if the
median protein really does have only a dozen labelled variants, the augmentation
question is worth asking; if not, it isn't. CPU-only, runs anywhere.

Outputs:
    results/tables/dataset_stats.csv      per-tier summary
    results/tables/dataset_stats.md       the same, plus headline numbers
    results/figures/variants_per_protein.png
    results/figures/tier_composition.png
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # no display on a headless machine
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
FIGURES = ROOT / "results" / "figures"
TABLES = ROOT / "results" / "tables"

TIER_ORDER = ["ultra_sparse", "sparse", "moderate", "rich"]
TIER_LABELS = {
    "ultra_sparse": "ultra-sparse\n(≤10)",
    "sparse": "sparse\n(11–30)",
    "moderate": "moderate\n(31–100)",
    "rich": "rich\n(>100)",
}


def load_all() -> pd.DataFrame:
    frames = []
    for split in ("train", "val", "test"):
        d = pd.read_parquet(PROCESSED / f"variants_{split}.parquet",
                            columns=["protein_id", "mutant", "label", "tier",
                                     "n_protein_variants"])
        frames.append(d.assign(split=split))
    return pd.concat(frames, ignore_index=True)


def main() -> None:
    df = load_all()
    manifest = pd.read_csv(PROCESSED / "protein_manifest.csv")

    per_tier = (
        df.groupby("tier")
        .agg(proteins=("protein_id", "nunique"),
             variants=("mutant", "size"),
             frac_pathogenic=("label", "mean"))
        .reindex(TIER_ORDER)
        .reset_index()
    )
    per_tier["median_variants_per_protein"] = [
        manifest.loc[manifest["tier"] == t, "n_protein_variants"].median() for t in TIER_ORDER
    ]

    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    per_tier.to_csv(TABLES / "dataset_stats.csv", index=False)

    vus_line = ""
    vus_path = PROCESSED / "clinvar_vus_pool.parquet"
    if vus_path.exists():
        vus = pd.read_parquet(vus_path, columns=["protein_id"])
        vus_line = (f"- ClinVar VUS awaiting classification in these proteins: "
                    f"**{len(vus):,}** across **{vus.protein_id.nunique():,}** proteins "
                    f"({len(vus) / len(df):.1f}x the labelled set)")

    lines = [
        "# Clinical benchmark: dataset statistics",
        "",
        f"- Proteins: **{df.protein_id.nunique():,}**",
        f"- Labelled variants: **{len(df):,}** "
        f"({df.label.mean():.1%} pathogenic)",
        f"- Median labelled variants per protein: "
        f"**{manifest.n_protein_variants.median():.0f}**  "
        f"(the raw ProteinGym release has a median of 12 across all 2,525 proteins; this is "
        f"higher because `build_splits.py` drops the 225 proteins with fewer than 4 variants)",
        f"- Proteins with 10 or fewer labelled variants: "
        f"**{(manifest.n_protein_variants <= 10).sum():,}** "
        f"({(manifest.n_protein_variants <= 10).mean():.1%})",
        vus_line,
        "",
        "## By sparsity tier",
        "",
        per_tier.to_markdown(index=False, floatfmt=".3f"),
        "",
        "The `ultra_sparse` and `sparse` tiers are where augmentation is expected to pay",
        "off; `rich` is the control condition where it should not.",
    ]
    (TABLES / "dataset_stats.md").write_text("\n".join(l for l in lines if l is not None) + "\n")

    # --- figure 1: how scarce the labels are ---------------------------------------
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(manifest["n_protein_variants"], bins=60, range=(0, 120),
            color="#4C72B0", edgecolor="white")
    median = manifest["n_protein_variants"].median()
    ax.axvline(median, color="#C44E52", linestyle="--",
               label=f"median = {median:.0f} variants")
    ax.set_xlabel("labelled variants per protein")
    ax.set_ylabel("proteins")
    ax.set_title("Most proteins carry only a handful of labels")
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURES / "variants_per_protein.png", dpi=200)
    plt.close(fig)

    # --- figure 2: where the data actually sits ------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    x = [TIER_LABELS[t] for t in TIER_ORDER]
    axes[0].bar(x, per_tier["proteins"], color="#4C72B0")
    axes[0].set_ylabel("proteins")
    axes[0].set_title("Proteins per tier")
    axes[1].bar(x, per_tier["variants"], color="#55A868")
    axes[1].set_ylabel("labelled variants")
    axes[1].set_title("Variants per tier")
    for ax in axes:
        ax.tick_params(axis="x", labelsize=8)
    fig.suptitle("Half the proteins are label-scarce, but hold a small share of the data")
    fig.tight_layout()
    fig.savefig(FIGURES / "tier_composition.png", dpi=200)
    plt.close(fig)

    print(per_tier.to_string(index=False))
    print(f"\nwrote -> {TABLES}/dataset_stats.{{csv,md}}, {FIGURES}/*.png")


if __name__ == "__main__":
    main()
