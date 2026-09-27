"""Turn the ClinVar VUS pool into something ESM2 can score.

`clinvar_crosscheck.py` writes 626,880 ClinVar variants of uncertain significance that
fall in ProteinGym's clinical proteins. That table carries a gene, a transcript and a
protein-level substitution -- but no sequence, so `models/esm_features.py` cannot read
it. This script supplies the missing columns and, critically, checks that the
substitution refers to the sequence we are about to score.

Why the check is not optional
-----------------------------
ClinVar records a protein change against the submitter's transcript. ProteinGym pins one
RefSeq protein per gene. When the two disagree on isoform, `p.Arg327Gln` can land on a
position that holds a different residue, or past the end of the sequence. Building a
"mutated sequence" anyway would hand the model a variant that does not exist in the
molecule being embedded, and nothing downstream would notice: the features would be
well-formed and the scores plausible. So every row is verified against the sequence
(`seq[pos-1] == wild-type residue`) and mismatches are dropped and counted.

The `label` column is a sentinel (-1). These variants are unlabelled by definition --
that is the entire point of the deployment set. `score_vus.py` never reads it; it is
present only because the feature extractor's output schema has the field.

Sampling
--------
Feature extraction costs one forward pass per variant, and 626,880 of them does not fit
in a free Colab session. `--per-protein` caps how many VUS are kept per protein, which
keeps every protein represented instead of letting the handful of heavily sequenced
genes swallow the budget. Sampling is seeded and the seed is recorded in the output, so
the subsample is reproducible and can be stated in the manuscript.

Usage
-----
    uv run python scripts/build_vus_input.py --per-protein 25 --out data/processed/vus_input.parquet
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
PG_VARIANTS = ROOT / "data" / "raw" / "proteingym" / "clinical_substitutions.parquet"


def sequence_map(path: Path) -> dict[str, str]:
    """protein_id -> wild-type sequence, taken from the benchmark itself.

    Read from the raw ProteinGym table rather than the splits: the splits cover only the
    proteins that survived the split-size filter, while the VUS pool spans every protein
    in the benchmark.
    """
    df = pd.read_parquet(path, columns=["protein_id", "target_seq"])
    return dict(df.drop_duplicates("protein_id").itertuples(index=False, name=None))


def apply_substitution(seq: str, mutant: str) -> tuple[str | None, str]:
    """Return (mutated sequence, reason-if-rejected).

    Rejection reasons are returned rather than raised so the caller can count them by
    category: the mix of failure modes is itself worth reporting, because it measures
    how far ClinVar's transcripts drift from ProteinGym's chosen isoforms.
    """
    wt_aa, mt_aa = mutant[0], mutant[-1]
    try:
        pos = int(mutant[1:-1])
    except ValueError:
        return None, "unparseable"
    if pos < 1 or pos > len(seq):
        return None, "position out of range"
    if seq[pos - 1] != wt_aa:
        return None, "wild-type residue mismatch"
    if wt_aa == mt_aa:
        return None, "synonymous"
    return seq[: pos - 1] + mt_aa + seq[pos:], ""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vus", type=Path, default=PROCESSED / "clinvar_vus_pool.parquet")
    ap.add_argument("--manifest", type=Path, default=PROCESSED / "protein_manifest.csv")
    ap.add_argument("--sequences", type=Path, default=PG_VARIANTS)
    ap.add_argument("--out", type=Path, default=PROCESSED / "vus_input.parquet")
    ap.add_argument("--per-protein", type=int, default=0,
                    help="keep at most N VUS per protein (0 = keep all)")
    ap.add_argument("--tiers", nargs="*", default=None,
                    help="restrict to these sparsity tiers; omit for all")
    ap.add_argument("--max-len", type=int, default=1022,
                    help="drop proteins longer than the ESM2 context limit")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    vus = pd.read_parquet(args.vus)
    seqs = sequence_map(args.sequences)
    n_start = len(vus)

    # Tier comes from the manifest, so a VUS is described by the same sparsity label as
    # the classified variants in its protein. Proteins absent from the manifest have no
    # trained classifier to deploy, so they are dropped rather than given a tier.
    manifest = pd.read_csv(args.manifest)[["protein_id", "tier", "n_protein_variants"]]
    vus = vus.merge(manifest, on="protein_id", how="inner")
    n_in_manifest = len(vus)
    if args.tiers:
        vus = vus[vus["tier"].isin(args.tiers)]

    n_after_tier = len(vus)
    vus = vus[vus["protein_id"].isin(seqs)].copy()
    n_have_sequence = len(vus)
    vus["target_seq"] = vus["protein_id"].map(seqs)
    # ESM2 has a hard context limit. Long proteins are excluded here rather than silently
    # truncated: a truncated sequence shifts every downstream position by an unknown
    # amount, which would invalidate the substitution the row describes. This is the
    # single largest source of attrition and is reported as such.
    vus = vus[vus["target_seq"].str.len() <= args.max_len]
    n_within_len = len(vus)

    built = [apply_substitution(s, m)
             for s, m in zip(vus["target_seq"], vus["mutant"], strict=True)]
    vus["mutated_sequence"] = [b for b, _ in built]
    reasons = pd.Series([r for _, r in built], index=vus.index)
    rejected = reasons[reasons != ""].value_counts()
    vus = vus[vus["mutated_sequence"].notna()].copy()

    # Duplicate (protein, substitution) pairs occur when several ClinVar records describe
    # the same protein change on different transcripts. Scoring one of them repeatedly
    # would weight that variant more heavily in every summary statistic.
    before_dedup = len(vus)
    vus = vus.drop_duplicates(["protein_id", "mutant"]).reset_index(drop=True)

    n_scorable = len(vus)
    if args.per_protein:
        # `sample(frac=1)` then `head` per group: a groupby-apply that returns a slice of
        # each group trips pandas' include_groups deprecation, and this form is both
        # faster and free of it.
        vus = (vus.sample(frac=1.0, random_state=args.seed)
                  .groupby("protein_id", sort=False)
                  .head(args.per_protein)
                  .sort_values(["protein_id", "mutant"])
                  .reset_index(drop=True))

    # Sentinel, not a label. See the module docstring.
    vus["label"] = -1
    vus["annotation"] = "VUS"

    cols = ["mutated_sequence", "target_seq", "mutant", "protein_id", "annotation",
            "label", "n_protein_variants", "tier", "gene", "stars", "VariationID"]
    out = vus[cols].reset_index(drop=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.out, index=False)

    provenance = {
        "source_rows": int(n_start),
        "in_manifest": int(n_in_manifest),
        "after_tier_filter": int(n_after_tier),
        "have_reference_sequence": int(n_have_sequence),
        f"within_max_len_{args.max_len}": int(n_within_len),
        "rejected": {k: int(v) for k, v in rejected.items()},
        "duplicate_protein_changes_dropped": int(before_dedup - n_scorable),
        "scorable_before_cap": int(n_scorable),
        "per_protein_cap": args.per_protein or None,
        "seed": args.seed,
        "kept": int(len(out)),
        "proteins": int(out["protein_id"].nunique()),
        "tiers": {k: int(v) for k, v in out["tier"].value_counts().items()},
    }
    args.out.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")

    print(f"{n_start:,} VUS -> {len(out):,} scorable "
          f"across {out['protein_id'].nunique():,} proteins")
    if len(rejected):
        print("rejected:")
        for reason, count in rejected.items():
            print(f"  {count:>7,}  {reason}")
    print(out["tier"].value_counts().to_string())
    print(f"\nwrote -> {args.out}\n        {args.out.with_suffix('.json')}")


if __name__ == "__main__":
    main()
