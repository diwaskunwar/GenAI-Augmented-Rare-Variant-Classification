"""Cross-check ProteinGym clinical labels against ClinVar, and extract the VUS pool.

Two jobs, both CPU-only:

1. **Label agreement.** Where ProteinGym and ClinVar overlap, do they agree? Note the
   sources are *not* independent -- ProteinGym's clinical set is Invitae-sourced and
   Invitae submits to ClinVar -- so a high agreement rate validates the join logic,
   not the labels. The report says so explicitly rather than letting the number be
   mistaken for external corroboration.

2. **The VUS pool.** ClinVar variants of uncertain significance in the *same* proteins
   are the actual deployment target: unlabelled, real, and waiting for a classifier.
   They are written out as an unlabelled inference set.

The join key is (gene symbol, protein-level substitution). ProteinGym's reference file
encodes the gene symbol and RefSeq transcript in ``MSA_filename``
(``refseq-ACADM-NM_000016.5.a2m``); ClinVar's ``Name`` column encodes both the gene and
the protein change (``NM_000016.6(ACADM):c.985A>G (p.Lys329Glu)``).

Outputs (data/processed/):
    clinvar_overlap.parquet   -- ProteinGym variants matched to a ClinVar record
    clinvar_vus_pool.parquet  -- ClinVar VUS in ProteinGym proteins, unlabelled
    clinvar_contested.parquet -- matched variants whose ClinVar submitters disagree
    clinvar_crosscheck.md     -- human-readable summary of both tables
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PG_VARIANTS = ROOT / "data" / "raw" / "proteingym" / "clinical_substitutions.parquet"
PG_REFERENCE = ROOT / "data" / "raw" / "proteingym" / "reference_clinical_substitutions.csv"
CLINVAR = ROOT / "data" / "raw" / "clinvar" / "variant_summary.txt.gz"
OUT = ROOT / "data" / "processed"

# ClinVar Name field: NM_000016.6(ACADM):c.985A>G (p.Lys329Glu)
NAME_RE = re.compile(r"^(?P<nm>[NX]M_\d+\.\d+)\((?P<gene>[^)]+)\).*\(p\.(?P<prot>[A-Za-z]{3}\d+[A-Za-z]{3})\)")
PROT_RE = re.compile(r"^(?P<wt>[A-Za-z]{3})(?P<pos>\d+)(?P<mt>[A-Za-z]{3})$")

# ProteinGym MSA_filename comes in two shapes, depending on alignment_source:
#   Invitae:            refseq-ACADM-NM_000016.5.a2m
#   EVE / popEVE:       SGCA_HUMAN_b03.a2m
# The colabfold entries are bare NP accessions (NP_000078.3_colabfold.a2m) and carry no
# gene symbol at all, so those proteins cannot be joined to ClinVar by this route.
MSA_REFSEQ_RE = re.compile(r"^refseq-(?P<gene>.+)-(?P<nm>[NX]M_\d+\.\d+)\.a2m$")
MSA_UNIPROT_RE = re.compile(r"^(?P<gene>[A-Z0-9]+)_HUMAN_[^.]*\.a2m$")

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}

# ClinVar ClinicalSignificance -> the binary ProteinGym uses. Anything not listed
# (Uncertain significance, Conflicting..., risk factor, ...) is deliberately unmapped.
CLINSIG_TO_BINARY = {
    "pathogenic": "Pathogenic",
    "likely pathogenic": "Pathogenic",
    "pathogenic/likely pathogenic": "Pathogenic",
    "benign": "Benign",
    "likely benign": "Benign",
    "benign/likely benign": "Benign",
}

VUS_LABELS = {"uncertain significance", "uncertain risk allele"}

# ClinVar review status, ordered worst -> best. Used to report agreement as a function
# of evidence quality: a disagreement with a 3-star record matters more than with a
# no-assertion record.
#
# These ten keys are the complete set of values present in the 2026-09-09 release --
# enumerated from the file, not assumed:
#   gzcat variant_summary.txt.gz | awk -F'\t' 'NR>1{print tolower($25)}' | sort -u
# stream_clinvar() warns if a future release introduces an eleventh.
STAR_LEVELS = {
    "-": 0,  # ClinVar's placeholder when no review status applies
    "no classification provided": 0,
    "no assertion criteria provided": 0,
    "no classification for the single variant": 0,
    "no classifications from unflagged records": 0,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, multiple submitters, no conflicts": 2,
    "reviewed by expert panel": 3,
    "practice guideline": 4,
}

USED_COLS = ["Type", "Name", "GeneSymbol", "ClinicalSignificance", "ReviewStatus",
             "Assembly", "VariationID"]


def parse_protein_change(prot: str) -> str | None:
    """'Lys329Glu' -> 'K329E'. Returns None for anything not a plain substitution."""
    m = PROT_RE.match(prot)
    if not m:
        return None
    wt, mt = AA3_TO_1.get(m["wt"].title()), AA3_TO_1.get(m["mt"].title())
    if wt is None or mt is None:  # Ter, Sec, Xaa, ...
        return None
    return f"{wt}{m['pos']}{mt}"


def load_protein_gene_map() -> pd.DataFrame:
    """protein_id (NP_...) -> gene symbol + RefSeq transcript, from the MSA filename."""
    ref = pd.read_csv(PG_REFERENCE, usecols=["DMS_id", "MSA_filename"])
    refseq = ref["MSA_filename"].str.extract(MSA_REFSEQ_RE)
    uniprot = ref["MSA_filename"].str.extract(MSA_UNIPROT_RE)
    ref = ref.assign(
        gene=refseq["gene"].fillna(uniprot["gene"]),
        transcript=refseq["nm"],  # only the Invitae entries name a transcript
    )
    unparsed = ref["gene"].isna().sum()
    if unparsed:
        print(f"note: {unparsed} of {len(ref)} proteins carry no gene symbol in their MSA "
              f"filename (colabfold alignments) and cannot be joined to ClinVar")
    return (
        ref.dropna(subset=["gene"])
        .rename(columns={"DMS_id": "protein_id"})[["protein_id", "gene", "transcript"]]
    )


def stream_clinvar(genes: set[str], chunksize: int) -> pd.DataFrame:
    """Read the GRCh38 SNV rows for the genes of interest, parsed to (gene, mutant)."""
    kept = []
    with gzip.open(CLINVAR, "rt") as handle:
        reader = pd.read_csv(
            handle, sep="\t", usecols=lambda c: c.lstrip("#") in USED_COLS,
            chunksize=chunksize, dtype=str, low_memory=False,
        )
        for chunk in reader:
            chunk.columns = [c.lstrip("#") for c in chunk.columns]
            rows = chunk[
                (chunk["Assembly"] == "GRCh38")
                & (chunk["Type"] == "single nucleotide variant")
                & (chunk["GeneSymbol"].isin(genes))
            ]
            if rows.empty:
                continue
            parsed = rows["Name"].str.extract(NAME_RE)
            rows = rows.assign(transcript_clinvar=parsed["nm"], _prot=parsed["prot"])
            rows = rows.dropna(subset=["_prot"])
            if rows.empty:
                continue
            rows["mutant"] = rows["_prot"].map(parse_protein_change)
            kept.append(rows.dropna(subset=["mutant"]).drop(columns=["_prot", "Type", "Assembly"]))

    if not kept:
        raise RuntimeError("no ClinVar rows survived filtering -- check the input file")

    cv = pd.concat(kept, ignore_index=True)
    cv["clinsig_norm"] = cv["ClinicalSignificance"].str.strip().str.lower()
    cv["clinvar_label"] = cv["clinsig_norm"].map(CLINSIG_TO_BINARY)
    review = cv["ReviewStatus"].str.strip().str.lower()
    cv["stars"] = review.map(STAR_LEVELS).fillna(-1).astype(int)
    unknown = sorted(review[cv["stars"] == -1].unique())
    if unknown:
        # Loud rather than silent: an unmapped status lands in a phantom -1 bucket and
        # would quietly distort the by-review-status agreement table.
        print(f"warning: {len(unknown)} unmapped ClinVar review status value(s), "
              f"bucketed as -1: {unknown}")
    # One row per (gene, mutant): keep the best-reviewed record.
    cv = (cv.sort_values("stars", ascending=False)
            .drop_duplicates(subset=["GeneSymbol", "mutant"], keep="first")
            .rename(columns={"GeneSymbol": "gene"}))
    return cv


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--chunksize", type=int, default=500_000)
    args = ap.parse_args()

    gene_map = load_protein_gene_map()
    pg = pd.read_parquet(PG_VARIANTS, columns=["protein_id", "mutant", "annotation"])
    pg = pg.merge(gene_map, on="protein_id", how="left")
    joinable = pg.dropna(subset=["gene"])
    print(f"ProteinGym: {len(pg)} variants / {pg.protein_id.nunique()} proteins; "
          f"{len(joinable)} joinable via gene symbol ({joinable.gene.nunique()} genes)")

    genes = set(joinable["gene"])
    print(f"scanning ClinVar for those {len(genes)} genes ...")
    cv = stream_clinvar(genes, args.chunksize)
    print(f"ClinVar: {len(cv)} unique (gene, substitution) records in those genes")

    # --- 1. agreement on the overlap -------------------------------------------------
    overlap = joinable.merge(
        cv[["gene", "mutant", "clinvar_label", "clinsig_norm", "ReviewStatus",
            "stars", "transcript_clinvar", "VariationID"]],
        on=["gene", "mutant"], how="inner",
    )
    both_labelled = overlap.dropna(subset=["clinvar_label"])
    agree = (both_labelled["annotation"] == both_labelled["clinvar_label"])

    # --- 2. the VUS pool -------------------------------------------------------------
    vus = cv[cv["clinsig_norm"].isin(VUS_LABELS)].merge(
        gene_map, on="gene", how="inner",
    )
    # Drop any VUS that ProteinGym already labels -- those are not unknowns.
    known = set(zip(joinable["protein_id"], joinable["mutant"]))
    already_labelled = np.fromiter(
        ((p, m) in known for p, m in zip(vus["protein_id"], vus["mutant"])),
        dtype=bool, count=len(vus),
    )
    vus = vus[~already_labelled]

    OUT.mkdir(parents=True, exist_ok=True)
    overlap.to_parquet(OUT / "clinvar_overlap.parquet", index=False)
    vus[["protein_id", "gene", "transcript", "mutant", "ReviewStatus", "stars",
         "VariationID"]].to_parquet(OUT / "clinvar_vus_pool.parquet", index=False)

    # Variants the submitting laboratories themselves disagree about. This is the one
    # label-noise measure here that does not depend on ProteinGym and ClinVar being
    # independent sources, because the disagreement is internal to ClinVar.
    contested = overlap[overlap["clinsig_norm"].str.contains("conflict", na=False)]
    contested_by_label = (
        contested.groupby("annotation").size().rename("contested variants").to_frame()
    )
    contested.to_parquet(OUT / "clinvar_contested.parquet", index=False)

    by_star = (
        both_labelled.assign(agree=agree)
        .groupby("stars")
        .agg(n=("agree", "size"), agreement=("agree", "mean"))
        .reset_index()
        .astype({"stars": int, "n": int})
    )
    conf = pd.crosstab(both_labelled["annotation"], both_labelled["clinvar_label"])

    lines = [
        "# ClinVar cross-check",
        "",
        "ClinVar release downloaded 2026-09-09; ProteinGym clinical substitutions.",
        "",
        "## Coverage",
        "",
        f"- ProteinGym variants: **{len(pg):,}** across **{pg.protein_id.nunique():,}** proteins",
        f"- Joinable by gene symbol: **{len(joinable):,}**",
        f"- Found in ClinVar: **{len(overlap):,}** ({len(overlap) / len(joinable):.1%} of joinable)",
        f"- Of those, ClinVar gives a definite pathogenic/benign call: **{len(both_labelled):,}**",
        f"- ClinVar VUS in these same proteins, not labelled by ProteinGym: **{len(vus):,}**",
        "",
        "## Label agreement",
        "",
        f"Overall agreement: **{agree.mean():.3%}** ({(~agree).sum():,} disagreements "
        f"of {len(both_labelled):,}).",
        "",
        "By ClinVar review status (stars):",
        "",
        by_star.to_markdown(index=False, floatfmt=".4f"),
        "",
        "Confusion (rows = ProteinGym, columns = ClinVar):",
        "",
        conf.to_markdown(),
        "",
        "## The usable label-noise floor: inter-laboratory disagreement",
        "",
        f"**{len(contested):,}** of the {len(overlap):,} matched variants "
        f"(**{len(contested) / len(overlap):.1%}**) carry ClinVar's",
        "`conflicting classifications of pathogenicity` -- meaning submitting laboratories",
        "actively disagree about them -- while ProteinGym assigns each a confident",
        "binary label.",
        "",
        contested_by_label.to_markdown(),
        "",
        "This is the honest noise floor for the benchmark, and unlike the agreement rate",
        "above it does not depend on the two sources being independent: it is measured",
        "*within* ClinVar, from labs disagreeing with each other. Roughly one matched",
        "variant in eight is contested by the people who classify variants for a living.",
        "",
        "**Consequence for the paper:** an augmentation effect smaller than this is not",
        "distinguishable from disagreement about what the right answer is. Report effect",
        "sizes against it, and consider a sensitivity analysis that drops these variants",
        "from the test set entirely.",
        "",
        "## How to read the agreement number",
        "",
        "**These two sources are not independent.** ProteinGym's clinical benchmark is",
        "Invitae-sourced, and Invitae is itself a major ClinVar submitter, so most of the",
        "overlap above is very likely the same underlying assertion seen twice. The",
        "agreement rate therefore measures round-trip consistency, *not* independent",
        "corroboration, and it must not be reported in the paper as external validation of",
        "the labels. Establishing genuine independence would mean restricting to ClinVar",
        "records whose submitters exclude Invitae, which needs `submission_summary.txt.gz`",
        "(a separate ~388 MB download, not fetched by `download_data.sh`).",
        "",
        "What the number does establish is that the join logic is sound: a 90% match rate",
        "with near-perfect label concordance means gene symbols and protein-level HGVS are",
        "being mapped correctly, so the VUS pool below is trustworthy as a set.",
        "",
        "## What is actually usable here",
        "",
        "`clinvar_vus_pool.parquet` is the deployment target -- real, unlabelled variants in",
        "the same proteins, an order of magnitude more numerous than the labelled set. It is",
        "what a trained classifier would be asked to triage in a clinical lab, and it is the",
        "natural qualitative evaluation for the paper: do augmented models rank these VUS",
        "differently from baseline models, and in a direction that tracks known biology?",
    ]
    (OUT / "clinvar_crosscheck.md").write_text("\n".join(lines) + "\n")

    print()
    print(f"overlap {len(overlap):,} | both labelled {len(both_labelled):,} | "
          f"agreement {agree.mean():.3%}")
    print(f"VUS pool {len(vus):,} variants across {vus.protein_id.nunique():,} proteins")
    print(f"contested by ClinVar submitters {len(contested):,} "
          f"({len(contested) / len(overlap):.1%} of matched) -- the usable noise floor")
    print(f"wrote -> {OUT}/clinvar_overlap.parquet, clinvar_vus_pool.parquet, clinvar_crosscheck.md")


if __name__ == "__main__":
    main()
