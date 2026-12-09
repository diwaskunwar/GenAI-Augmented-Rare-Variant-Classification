"""Put AlphaMissense scores on the benchmark's variants, for the external comparison.

ProteinGym's clinical score files come from dbNSFP 4.4a, which predates AlphaMissense,
so the predictor most often cited as the current state of the art is missing from them.
AlphaMissense publishes scores for every possible substitution in the canonical UniProt
isoform of every human protein; the benchmark pins one RefSeq protein per gene. The two
are joined only where the sequences are provably the same molecule.

1. Map each RefSeq accession to UniProtKB with UniProt's ID-mapping service, fetching
   each candidate's sequence. The result is cached, so the service is asked once.
2. Keep a protein only if a mapped UniProt sequence is *identical* to the benchmark's
   wild-type sequence. Then a substitution's position means the same residue in both,
   and no isoform offset can move a score onto the wrong residue (the failure mode that
   cost the ClinVar join 4.3% of its rows).
3. Stream the AlphaMissense table once and keep those proteins' substitutions.

AlphaMissense was trained without clinical labels: on population frequency and
primate variation, with structure from AlphaFold. ClinVar was used to choose its
classification thresholds, not to fit it, and the score used here is the raw
probability, so it sits with the predictors that did not see clinical labels. That
choice is stated in the table rather than buried.

Download (CC BY-NC-SA 4.0, about 1.2 GB):
    https://zenodo.org/records/8208688/files/AlphaMissense_aa_substitutions.tsv.gz
into data/raw/alphamissense/.

Output:
    data/raw/alphamissense/benchmark_scores.csv -- protein, mutant, AlphaMissense
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AM_DIR = ROOT / "data" / "raw" / "alphamissense"
API = "https://rest.uniprot.org/idmapping"


def _get(url: str, data: bytes | None = None) -> bytes:
    req = urllib.request.Request(url, data=data,
                                 headers={"User-Agent": "rare-variant-benchmark/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()


def map_refseq(ids: list[str]) -> pd.DataFrame:
    """RefSeq protein accession -> UniProtKB accession and sequence, via ID mapping."""
    body = urllib.parse.urlencode({"from": "RefSeq_Protein", "to": "UniProtKB",
                                   "ids": ",".join(ids)}).encode()
    job = json.loads(_get(f"{API}/run", body))["jobId"]
    for _ in range(120):
        # Running jobs report a status; a finished one answers with its results instead.
        if json.loads(_get(f"{API}/status/{job}")).get("jobStatus") not in ("NEW", "RUNNING"):
            break
        time.sleep(5)
    else:
        raise SystemExit(f"UniProt ID mapping job {job} did not finish in ten minutes")
    raw = _get(f"{API}/uniprotkb/results/stream/{job}"
               "?fields=accession,reviewed,sequence&format=tsv")
    table = pd.read_csv(io.BytesIO(raw), sep="\t")
    table.columns = ["refseq", "uniprot", "reviewed", "sequence"]
    return table


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", type=Path, nargs="+", required=True,
                    help="variant parquets whose proteins need scores (train and test)")
    ap.add_argument("--am", type=Path,
                    default=AM_DIR / "AlphaMissense_aa_substitutions.tsv.gz")
    ap.add_argument("--out", type=Path, default=AM_DIR / "benchmark_scores.csv")
    args = ap.parse_args()

    variants = pd.concat([pd.read_parquet(p, columns=["protein_id", "target_seq", "mutant"])
                          for p in args.variants], ignore_index=True)
    wild = variants.drop_duplicates("protein_id").set_index("protein_id")["target_seq"]

    cache = AM_DIR / "refseq_to_uniprot.tsv"
    if cache.exists():
        mapping = pd.read_csv(cache, sep="\t")
    else:
        parts = [map_refseq(list(wild.index[i:i + 500])) for i in range(0, len(wild), 500)]
        mapping = pd.concat(parts, ignore_index=True)
        AM_DIR.mkdir(parents=True, exist_ok=True)
        mapping.to_csv(cache, sep="\t", index=False)

    # Identical sequence or nothing. Prefer a reviewed entry when several match.
    mapping = mapping[mapping["sequence"] == mapping["refseq"].map(wild)]
    mapping = mapping.sort_values("reviewed").drop_duplicates("refseq")
    to_refseq = dict(zip(mapping["uniprot"], mapping["refseq"]))
    print(f"{len(wild):,} proteins; {mapping['refseq'].nunique():,} map to a UniProt "
          f"entry with an identical sequence", flush=True)

    if not args.am.exists():
        raise SystemExit(f"{args.am} is missing; see the module docstring for the download")
    wanted = set(zip(variants["protein_id"], variants["mutant"]))
    rows = []
    with gzip.open(args.am, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            uniprot, variant, score = line.split("\t", 3)[:3]
            refseq = to_refseq.get(uniprot)
            if refseq is not None and (refseq, variant) in wanted:
                rows.append((refseq, variant, float(score)))

    out = pd.DataFrame(rows, columns=["protein", "mutant", "AlphaMissense"])
    out.to_csv(args.out, index=False)
    print(f"{len(out):,} of {len(wanted):,} benchmark variants scored "
          f"({len(out) / len(wanted):.1%}) -> {args.out}")


if __name__ == "__main__":
    sys.exit(main())
