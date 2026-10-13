# Submission package

Built by `bash paper/build_submission.sh`. Everything here is regenerated from the result
files; nothing is edited by hand, so re-running the pipeline and rebuilding is the only
correct way to change a number in any of these documents.

## submission/manuscript/

| file | what it is | why it is separate |
|---|---|---|
| `manuscript.pdf` / `.docx` | main text, tables and figures inline | the reading copy |
| `title_page.pdf` / `.docx` | title, authors, affiliations, declarations summary | most journals require it separately so the body can go to reviewers without author identities |
| `tables.pdf` / `.docx` | every manuscript table | required separately by most portals |
| `figures.pdf` / `.docx` | every manuscript figure, one per page with caption | required separately by most portals |
| `cover_letter.pdf` / `.docx` | letter to the editors | — |

## submission/annexure/

| file | what it is |
|---|---|
| `annexure.pdf` / `.docx` | supplementary material: every arm trained, the four-family robustness check at both gene restrictions, per-draw extremes, compute cost and determinism, and how each claim could be falsified |
| `source_data/` | the result tables behind every number, as CSV and readable Markdown |
| `figures/` | all figures at full resolution, PDF and PNG |

## Before submitting

Three items are not mine to close and are deliberately left visible rather than filled in
with placeholders:

- [ ] **ORCIDs** for all three authors. Marked `TO DO` in `sub_titlepage.tex` and
      `main.tex`. Springer treats ORCID as optional, so the field is omitted rather than
      left as visible placeholder text.
- [ ] **Co-author approval** of the contributions statement and the declarations.
- [ ] **Make the repository public.** *Statements and Declarations* asserts that the code
      is released. That is a factual claim in a submitted manuscript, so it has to be true
      at the moment of submission, not afterwards.
- [ ] **Journal and editor** in `sub_coverletter.tex`, currently `[Journal name]`.
- [ ] **Word count** on the title page, which some portals require as a number.

## Known limits of this package

The manuscript reports five experiments as deferred for compute rather than design, with
their GPU-hour costs, in *Limitations*. If a reviewer asks for any of them, the stages are
implemented and in the repository; what was missing was quota, not code.
