#!/usr/bin/env bash
# Build the paper as PDF and DOCX.
#
#   bash build.sh          # both
#   bash build.sh pdf      # PDF only
#   bash build.sh docx     # DOCX only
#
# tectonic fetches TeX packages on demand, so there is no TeX distribution to install.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p build
what="${1:-all}"
TECTONIC="${TECTONIC:-$HOME/.local/bin/tectonic}"
PANDOC="${PANDOC:-$HOME/.local/bin/pandoc}"
DOCX="build/GenAI-Augmented-Rare-Variant-Classification.docx"

if [[ "$what" == "all" || "$what" == "pdf" ]]; then
  "$TECTONIC" -X compile main.tex --outdir build
  echo "-> $(pwd)/build/main.pdf"
fi

if [[ "$what" == "all" || "$what" == "docx" ]]; then
  # --lua-filter: LaTeX \paragraph becomes a level-4 heading, which --number-sections
  # would render as "4.3.0.1"; those are run-in lead-ins, not numbered subsections.
  "$PANDOC" main.tex --from=latex --to=docx \
    --bibliography=references.bib --citeproc --csl=template/apa.csl \
    --metadata reference-section-title="References" \
    --number-sections --lua-filter=unnumber-paragraphs.lua --lua-filter=figures-png.lua \
    --reference-doc=template/reference-submission.docx \
    --resource-path=.:figures:../code/results/figures \
    -o "$DOCX"
  echo "-> $(pwd)/$DOCX"
fi
