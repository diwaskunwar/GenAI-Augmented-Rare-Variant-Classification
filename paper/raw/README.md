# Manuscript sources

LaTeX sources for the manuscript and the submission package. Build from the repository
root, not from here:

```bash
bash paper/build.sh              # manuscript PDF + DOCX -> paper/raw/build/
bash paper/build_submission.sh   # the five submission files -> paper/submission/
```

`tectonic` fetches TeX packages on demand, so there is no TeX distribution to install.

## What you may edit

| Path | Contents |
|---|---|
| `sections/01_background.tex` … `08_annexure.tex` | The eight hand-written sections, in the order the journal expects them. |
| `main.tex` | Document assembly, the structured abstract, and the keyword list. |
| `preamble.tex` | Packages, spacing, and the title macro. |
| `references.bib` | Bibliography. |
| `sub_*.tex` | The separate submission documents: title page, tables, figures, cover letter, annexure. |

## What you must not edit

`sections/generated/` is written by `make_results.py` and overwritten on every run. Each
file carries a `DO NOT EDIT BY HAND` header, but the directory is the real guard: if a
number in the manuscript is wrong, fix the analysis or the builder, never the `.tex`.

```bash
cd code && uv run python ../paper/raw/make_results.py \
  --baseline proof_baseline \
  --arms proof_neighbour_1x_filtered proof_neighbour_1x_unfiltered \
         proof_threshold_1x_filtered proof_threshold_1x_unfiltered \
  --model "ESM2-8M, 539 proteins"
```

The `--arms` list is not a glob. Quoting a pattern there silently produces a table with
no arms in it rather than an error.

Every table reads a CSV from `code/results/tables/`. A table whose CSV is absent is
written as a comment and omitted, so the manuscript builds on a machine that has not run
the pipeline — with that table missing rather than stale.

## Supporting directories

| Path | Contents |
|---|---|
| `build/` | Build output, committed so the current PDF and DOCX are readable on GitHub. |
| `refs/` | PDFs of the five most-cited sources, for offline checking. |
| `template/` | Journal reference DOCX and the CSL style used for the DOCX conversion. |
| `*.lua` | Pandoc filters: PNG figure substitution, and unnumbered paragraph headings. |
