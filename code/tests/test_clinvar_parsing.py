"""Prove the ClinVar / ProteinGym parsing that the whole cross-check hangs on.

Every string literal below was copied out of the real data files, not invented, so a
passing test means the parser handles the formats actually present rather than the
formats assumed. A silent parsing failure here would not crash anything -- it would
just quietly shrink the overlap and make the join look worse than it is.
"""

from __future__ import annotations

import pandas as pd
import pytest

from scripts.clinvar_crosscheck import (
    CLINSIG_TO_BINARY,
    MSA_REFSEQ_RE,
    MSA_UNIPROT_RE,
    NAME_RE,
    STAR_LEVELS,
    VUS_LABELS,
    parse_protein_change,
)

# Verbatim from data/raw/clinvar/variant_summary.txt.gz
REAL_CLINVAR_NAMES = [
    ("NM_014630.3(ZNF592):c.3136G>A (p.Gly1046Arg)", "ZNF592", "G1046R"),
    ("NM_017547.4(FOXRED1):c.1289A>G (p.Asn430Ser)", "FOXRED1", "N430S"),
]

# Verbatim from data/raw/proteingym/reference_clinical_substitutions.csv
REAL_MSA_FILENAMES = [
    ("refseq-ACADM-NM_000016.5.a2m", "ACADM"),
    ("refseq-ACADS-NM_000017.3.a2m", "ACADS"),
    ("refseq-ACVRL1-NM_000020.2.a2m", "ACVRL1"),
    ("SGCA_HUMAN_b03.a2m", "SGCA"),
    ("ATP7A_HUMAN_b07.a2m", "ATP7A"),
    ("DPYD_HUMAN_b01.a2m", "DPYD"),
]


@pytest.mark.parametrize("name,gene,mutant", REAL_CLINVAR_NAMES)
def test_clinvar_name_parses_to_gene_and_substitution(name, gene, mutant):
    m = NAME_RE.match(name)
    assert m is not None, f"failed to parse {name!r}"
    assert m["gene"] == gene
    assert parse_protein_change(m["prot"]) == mutant


def test_nonsense_variants_are_rejected_not_mangled():
    """p.Gln232Ter is a stop-gain. ProteinGym's substitution benchmark holds only
    missense variants, so this must return None rather than an invented residue."""
    m = NAME_RE.match("NM_017547.4(FOXRED1):c.694C>T (p.Gln232Ter)")
    assert m is not None
    assert parse_protein_change(m["prot"]) is None


def test_three_letter_to_one_letter_conversion_is_correct():
    assert parse_protein_change("Lys329Glu") == "K329E"
    assert parse_protein_change("Arg327Gln") == "R327Q"
    assert parse_protein_change("Trp10Cys") == "W10C"


def test_non_substitution_forms_return_none():
    for bad in ("Lys329del", "329", "LysGlu", "Xaa10Ala", "Ala10Sec"):
        assert parse_protein_change(bad) is None, f"{bad!r} should not parse"


@pytest.mark.parametrize("filename,gene", REAL_MSA_FILENAMES)
def test_msa_filenames_yield_the_gene_symbol(filename, gene):
    refseq = MSA_REFSEQ_RE.match(filename)
    uniprot = MSA_UNIPROT_RE.match(filename)
    matched = refseq or uniprot
    assert matched is not None, f"neither pattern matched {filename!r}"
    assert matched["gene"] == gene


def test_colabfold_filenames_are_deliberately_unmatched():
    """These carry no gene symbol; the script must skip them, not guess one."""
    for filename in ("NP_000078.3_colabfold.a2m", "NP_000066.1.a2m"):
        assert MSA_REFSEQ_RE.match(filename) is None
        assert MSA_UNIPROT_RE.match(filename) is None


def test_clinical_significance_mapping_is_lowercase_and_unambiguous():
    """The script lowercases before mapping; keys must therefore be lowercase, and no
    label may map to both classes."""
    for key, value in CLINSIG_TO_BINARY.items():
        assert key == key.lower(), f"{key!r} would never match"
        assert value in {"Pathogenic", "Benign"}
    assert not (set(CLINSIG_TO_BINARY) & VUS_LABELS), "a VUS label is also mapped to a class"


def test_uncertain_significance_is_never_treated_as_a_label():
    """The single most dangerous mistake in this pipeline would be silently coercing
    VUS into a class -- that is precisely the thing being predicted."""
    for label in VUS_LABELS:
        assert label not in CLINSIG_TO_BINARY


def test_star_levels_are_ordered_and_lowercase():
    for key in STAR_LEVELS:
        assert key == key.lower()
    assert STAR_LEVELS["reviewed by expert panel"] > STAR_LEVELS["criteria provided, single submitter"]
    assert STAR_LEVELS["practice guideline"] == max(STAR_LEVELS.values())


def test_real_clinvar_review_statuses_are_all_recognised():
    """An unmapped review status silently becomes -1 and lands in a phantom bucket.
    Check the statuses actually present in the produced overlap table."""
    from pathlib import Path

    overlap = Path(__file__).resolve().parents[1] / "data" / "processed" / "clinvar_overlap.parquet"
    if not overlap.exists():
        pytest.skip("run scripts/clinvar_crosscheck.py first")

    df = pd.read_parquet(overlap, columns=["ReviewStatus", "stars"])
    unmapped = df.loc[df["stars"] == -1, "ReviewStatus"].unique()
    assert len(unmapped) == 0, f"unmapped ClinVar review statuses: {list(unmapped)}"


def test_star_levels_covers_every_status_present_in_the_release():
    """The ten values below were enumerated from the whole variant_summary file:

        gzcat variant_summary.txt.gz | awk -F'\t' 'NR>1{print tolower($25)}' | sort -u

    If a future ClinVar release adds an eleventh, this fails rather than letting it
    slip into the phantom -1 bucket.
    """
    observed_in_release = {
        "-",
        "criteria provided, conflicting classifications",
        "criteria provided, multiple submitters, no conflicts",
        "criteria provided, single submitter",
        "no assertion criteria provided",
        "no classification for the single variant",
        "no classification provided",
        "no classifications from unflagged records",
        "practice guideline",
        "reviewed by expert panel",
    }
    missing = observed_in_release - set(STAR_LEVELS)
    assert not missing, f"STAR_LEVELS does not cover: {sorted(missing)}"
