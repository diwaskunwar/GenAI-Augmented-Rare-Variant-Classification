#!/usr/bin/env bash
# Build the IEEE journal PDF and its supplementary tables: regenerate sections_ieee/ then
# compile into build/.
set -euo pipefail
cd "$(dirname "$0")"
python3 make_ieee.py
out="${TMPDIR:-/tmp}/ieee_build"; mkdir -p "$out"; cp references_ieee.bib ieee_ctl.bib "$out/"
pdflatex -interaction=nonstopmode -output-directory="$out" main_ieee_journal.tex >/dev/null || true
( cd "$out" && bibtex main_ieee_journal >/dev/null )
pdflatex -interaction=nonstopmode -output-directory="$out" main_ieee_journal.tex >/dev/null
pdflatex -interaction=nonstopmode -output-directory="$out" main_ieee_journal.tex >/dev/null
pdflatex -interaction=nonstopmode -output-directory="$out" supp_ieee_tables.tex >/dev/null
mkdir -p build
cp "$out/main_ieee_journal.pdf" build/label-not-the-sequence-ieee.pdf
cp "$out/supp_ieee_tables.pdf" build/label-not-the-sequence-ieee-supplementary-tables.pdf
grep -E 'Output written' "$out/main_ieee_journal.log" "$out/supp_ieee_tables.log" | sed 's/.*Output written on //'
echo "errors: $(grep -cE '^! ' "$out/main_ieee_journal.log" || true)  overfull: $(grep -c 'Overfull \\hbox' "$out/main_ieee_journal.log" || true)  undefined: $(grep -cE 'undefined' "$out/main_ieee_journal.log" || true)  warnings: $(grep -c 'Warning' "$out/main_ieee_journal.log" || true)"
