# Submission package

Everything a journal needs, built from `paper/raw/` and committed so it can be read on
GitHub without a TeX installation. Nothing here is edited by hand — regenerate it with:

```bash
bash paper/build_submission.sh
```

Each document is provided as both PDF and DOCX, because Springer-family journals accept
either and some editorial systems require the editable format.

## `manuscript/` — the five files that get uploaded

| File | What it is |
|---|---|
| `title_page` | Title, all authors, affiliations, corresponding author. Kept separate so the manuscript body can be sent to reviewers anonymously. |
| `manuscript` | The article itself: structured abstract, keywords, Background, Methods, Results, Discussion, Conclusions, Abbreviations, Declarations, References. Line-numbered and spaced for review. |
| `tables` | All numbered tables, collected. Most journals want these after the references rather than inline. |
| `figures` | All numbered figures with captions. |
| `cover_letter` | Letter to the editor. **The journal name is still a placeholder** — see the checklist. |

## `annexure/` — supplementary material

| Path | What it is |
|---|---|
| `annexure.pdf` / `.docx` | Supplementary tables, the full arm list, the pre-registered claims and their verdicts, and the compute budget. |
| `figures/` | 18 files — every figure as both PDF (vector, for print) and PNG (for the web). |
| `source_data/` | 76 files — the CSV and Markdown tables behind every number in the manuscript. A reader can check any reported figure against the file it came from without rerunning anything. |

## Reading order for a reviewer

`manuscript.pdf` alone is the article. `annexure.pdf` answers "how was this computed and
what did it cost". `source_data/` answers "is that number real".

## Before submitting

See `../submission_checklist.md`. The items that are still open are the ones that need a
human: ORCIDs, one affiliation, the journal and editor name in the cover letter, and the
word count.
