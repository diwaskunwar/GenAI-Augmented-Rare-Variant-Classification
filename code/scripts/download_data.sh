#!/usr/bin/env bash
# Re-download every external resource used by this project.
# Usage: bash code/scripts/download_data.sh
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PG="$ROOT/data/raw/proteingym"
CV="$ROOT/data/raw/clinvar"
EXT="$ROOT/external"
mkdir -p "$PG" "$CV" "$EXT"

echo "==> ProteinGym (AWS Open Data registry, s3://proteingym)"
for f in clinical_substitutions.parquet clinical_indels.parquet \
         DMS_substitutions.parquet DMS_indels.parquet; do
  curl -fL --retry 3 -o "$PG/$f" "https://proteingym.s3.amazonaws.com/$f"
done
curl -fL --retry 3 -o "$PG/reference_clinical_substitutions.csv" \
  "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/clinical_substitutions.csv"

echo "==> ClinVar (NCBI FTP)"
curl -fL --retry 3 -o "$CV/variant_summary.txt.gz" \
  "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
curl -fL --retry 3 -o "$CV/clinvar.vcf.gz" \
  "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
curl -fL --retry 3 -o "$CV/clinvar.vcf.gz.tbi" \
  "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi"

echo "==> Model / benchmark source repos (shallow)"
for r in OATML-Markslab/ProteinGym facebookresearch/esm evo-design/evo; do
  n=$(basename "$r")
  [ -d "$EXT/$n" ] || git clone --depth 1 "https://github.com/$r.git" "$EXT/$n"
done

echo "Done. Optional extras not fetched by default:"
echo "  - ClinVar submission_summary.txt.gz (~388 MB, per-submitter classifications)"
echo "  - ProteinGym MSAs / model weights (hundreds of GB; fetch per-protein on demand)"
