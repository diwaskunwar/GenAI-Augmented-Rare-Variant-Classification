#!/usr/bin/env bash
# Assemble the submission package: every file a journal portal asks for, each in the
# format it asks for it in.
#
#   bash build_submission.sh
#
# Output lands in submission/manuscript/ and submission/annexure/. Both are rebuilt from
# scratch each run, so nothing stale survives a regeneration of the result tables.
#
# Every document shares preamble.tex, so the separate tables file and the tables inside
# the manuscript cannot drift apart: both \input the same generated sources.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

TECTONIC="${TECTONIC:-$HOME/.local/bin/tectonic}"
PANDOC="${PANDOC:-$HOME/.local/bin/pandoc}"
MS="../submission/manuscript"
AX="../submission/annexure"

# The package is rebuilt from scratch so a renamed or deleted file cannot linger, but
# README.md is written by hand and explains the directory to anyone reading it on GitHub.
# A plain rm -rf deleted it once already.
README_KEEP=""
if [[ -f ../submission/README.md ]]; then
  README_KEEP="$(mktemp)"
  cp ../submission/README.md "$README_KEEP"
fi
rm -rf ../submission
mkdir -p "$MS" "$AX" build
if [[ -n "$README_KEEP" ]]; then
  mv "$README_KEEP" ../submission/README.md
fi

pdf() {  # pdf <texfile> <destination>
  "$TECTONIC" -X compile "$1.tex" --outdir build >/dev/null
  cp "build/$1.pdf" "$2"
  echo "    $(basename "$2")"
}

docx() {  # docx <texfile> <destination>
  "$PANDOC" "$1.tex" --from=latex --to=docx \
    --bibliography=references.bib --citeproc --csl=template/apa.csl \
    --metadata reference-section-title="References" --metadata link-citations=true \
    --lua-filter=unnumber-paragraphs.lua --lua-filter=figures-png.lua --lua-filter=resolve-xr.lua \
    --reference-doc=template/reference-submission.docx \
    --resource-path=.:figures:../../code/results/figures \
    -o "$2"
  echo "    $(basename "$2")"
}

echo "==> manuscript"
# The main text keeps --number-sections; the standalone tables and figures files must not
# have it, or their headings acquire section numbers that do not match the manuscript's.
# Kept intermediates in .aux/ let the annexure resolve references into the main text.
mkdir -p .aux
"$TECTONIC" -X compile main.tex --outdir .aux --keep-intermediates >/dev/null
cp .aux/main.pdf "$MS/manuscript.pdf"; echo "    manuscript.pdf"
"$PANDOC" main.tex --from=latex --to=docx \
  --bibliography=references.bib --citeproc --csl=template/apa.csl \
  --metadata reference-section-title="References" --metadata link-citations=true \
  --number-sections --lua-filter=unnumber-paragraphs.lua --lua-filter=figures-png.lua --lua-filter=resolve-xr.lua \
  --reference-doc=template/reference-submission.docx \
  --resource-path=.:figures:../../code/results/figures \
  -o "$MS/manuscript.docx"; echo "    manuscript.docx"

pdf  sub_titlepage   "$MS/title_page.pdf"
docx sub_titlepage   "$MS/title_page.docx"
pdf  sub_tables      "$MS/tables.pdf"
docx sub_tables      "$MS/tables.docx"
pdf  sub_figures     "$MS/figures.pdf"
docx sub_figures     "$MS/figures.docx"
pdf  sub_coverletter "$MS/cover_letter.pdf"
docx sub_coverletter "$MS/cover_letter.docx"

echo "==> annexure"
pdf  sub_annexure "$AX/annexure.pdf"
docx sub_annexure "$AX/annexure.docx"

# Journals increasingly ask for the underlying numbers, and a reviewer who wants to check
# a table should not have to clone a repository to do it.
mkdir -p "$AX/source_data"
# test_* are fixtures written by the unit tests, not results. Shipping them would put
# files named after assertions in front of a reviewer looking for data.
shopt -s nullglob
for f in ../../code/results/tables/*.csv ../../code/results/tables/*.md; do
  case "$(basename "$f")" in test_*) continue ;; esac
  cp "$f" "$AX/source_data/"
done
shopt -u nullglob
echo "    source_data/ ($(ls -1 "$AX/source_data" | wc -l | tr -d ' ') files)"

mkdir -p "$AX/figures"
cp ../../code/results/figures/*.pdf ../../code/results/figures/*.png "$AX/figures/" 2>/dev/null || true
echo "    figures/ ($(ls -1 "$AX/figures" | wc -l | tr -d ' ') files)"

echo
echo "package:"
find ../submission -type f | sort | sed 's/^/  /'
echo
du -sh ../submission
