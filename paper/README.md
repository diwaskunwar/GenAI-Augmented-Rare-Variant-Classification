# The manuscript

Three directories, one rule: **nothing in `submission/` is authored, and nothing in
`raw/` is a deliverable.**

```
paper/
  raw/          everything that is written or generated: LaTeX, bibliography,
                figures, templates, and the scripts that build them
  submission/   the journal package, rebuilt from raw/ on demand (gitignored)
  notes/        provenance: every number in the prose traced to its result file
```

## Building

```bash
bash paper/build.sh              # manuscript only -> paper/raw/build/
bash paper/build_submission.sh   # the full package -> paper/submission/
```

Both are thin wrappers over the scripts in `raw/`, so the commands documented elsewhere
in this repository keep working.

## Numbers are never retyped

`raw/make_results.py` reads `code/results/tables/*.csv` and writes the generated LaTeX
into `raw/sections/`. Hand-transcribing a number into a manuscript is an easy way to
publish a wrong table, so no number is typed:

```bash
cd code && uv run python ../paper/raw/make_results.py \
  --baseline proof_baseline \
  --arms proof_neighbour_1x_unfiltered proof_neighbour_1x_filtered \
         proof_threshold_1x_unfiltered proof_threshold_1x_filtered \
  --model "ESM2-8M, 539 proteins"
```

Files in `raw/sections/` ending `_generated.tex` carry a header saying so. Editing one by
hand is always wrong: the next build overwrites it, and the manuscript would disagree
with the result files in the meantime.

## The submission package

`submission/manuscript/` holds the manuscript, a separate title page, tables, figures and
a cover letter, each as both PDF and DOCX, because most portals ask for them separately.
`submission/annexure/` holds the annexure in both formats, every result table as source
data, and the figures at full resolution.

Every document shares `raw/preamble.tex` and inputs the same generated sources, so the
standalone tables file cannot drift from the tables inside the manuscript. That drift is
the usual failure of separate-file submissions.

See `../paper/submission_checklist.md` for what each file is and what still has to be
done by a human before submitting.
