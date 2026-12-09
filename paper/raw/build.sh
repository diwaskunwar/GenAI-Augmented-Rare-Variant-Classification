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
NAME="GenAI-Augmented-Rare-Variant-Classification"
DOCX="build/$NAME.docx"
PDF="build/$NAME.pdf"

if [[ "$what" == "all" || "$what" == "pdf" ]]; then
  # Intermediates go to .aux/ (gitignored): the annexure, a separate document, resolves
  # its references into the main text against .aux/main.aux, so main builds first.
  mkdir -p .aux
  "$TECTONIC" -X compile main.tex --outdir .aux --keep-intermediates --keep-logs
  cp .aux/main.pdf build/main.pdf
  # Submission portals take the filename as the document's name, so the PDF carries the
  # same one as the DOCX rather than "main.pdf".
  cp build/main.pdf "$PDF"
  echo "-> $(pwd)/$PDF"
  "$TECTONIC" -X compile sub_annexure.tex --outdir .aux --keep-intermediates --keep-logs
  cp .aux/sub_annexure.pdf "build/$NAME-annexure.pdf"
  echo "-> $(pwd)/build/$NAME-annexure.pdf"
fi

if [[ "$what" == "all" || "$what" == "docx" ]]; then
  # --lua-filter: LaTeX \paragraph becomes a level-4 heading, which --number-sections
  # would render as "4.3.0.1"; those are run-in lead-ins, not numbered subsections.
  "$PANDOC" main.tex --from=latex --to=docx \
    --bibliography=references.bib --citeproc --csl=template/apa.csl \
    --metadata reference-section-title="References" \
    --number-sections --lua-filter=unnumber-paragraphs.lua --lua-filter=figures-png.lua \
    --reference-doc=template/reference-submission.docx \
    --resource-path=.:figures:../../code/results/figures \
    -o "$DOCX"
  echo "-> $(pwd)/$DOCX"
fi

if [[ "$what" == "all" ]]; then
  echo
  echo "sizes:"
  du -h "$PDF" "$DOCX" | sed "s|$(pwd)/||"
fi
