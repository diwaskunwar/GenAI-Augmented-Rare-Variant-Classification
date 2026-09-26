# paper/

```bash
bash build.sh          # -> build/main.pdf  AND  build/*.docx
bash build.sh pdf      # PDF only (tectonic; no TeX install needed)
bash build.sh docx     # Word only (pandoc; citations resolved from references.bib)
```

Tooling lives in `~/.local/bin` (`tectonic`, `pandoc`) — both single binaries, no
system TeX or package manager involved. Override with `$TECTONIC` / `$PANDOC`.

```
main.tex          root document (also Overleaf-ready)
sections/         01_introduction, 02_related_work, 03_data, 04_methods,
                  05_results, 055_case_study, 06_discussion
  05_results_generated.tex   GENERATED -- do not edit by hand
make_results.py   emits the results tables straight from code/results/tables/*.csv
references.bib    the five citations, verified DOIs
refs/             PDFs of all five
notes/            claims.md (pre-registered predictions + outcomes), experiment_plan.md
unnumber-paragraphs.lua   pandoc filter: \paragraph lead-ins must not be numbered "4.3.0.1"
figures-png.lua   pandoc filter: force .png — extensionless \includegraphics resolves
                  to the PDF copy, which Word cannot embed, and the figure is dropped
                  silently (the DOCX ships with no images at all)
build/            compiled PDF and DOCX
```

## Figures

All six are generated from the real data by `../code/scripts/make_figures.py`, as PNG
(for Word) and PDF (for LaTeX):

| figure | content |
|---|---|
| `fig1_pipeline` | system overview — the two arms diverge at one box |
| `fig2_scarcity` | label scarcity; proteins vs. labels per tier |
| `fig3_controlled` | the controlled comparison, annotated with measured disagreement |
| `fig4_arm_effects` | ΔAUROC per arm per tier |
| `fig5_scale` | zero-shot vs. supervised across model scale |
| `fig6_case_study` | SDHC end to end |

Figures 1 and 3 are schematics of the method; the rest plot data read from
`code/results/`. Regenerate with `cd ../code && uv run python scripts/make_figures.py`.

## Numbers are never retyped

`make_results.py` reads the metric CSVs and writes `sections/05_results_generated.tex`.
Hand-transcribing numbers into a manuscript is an easy way to publish a wrong table, so
the tables are generated:

```bash
cd ../code && uv run python ../paper/make_results.py \
  --baseline proof_baseline \
  --arms proof_neighbour_1x_unfiltered proof_neighbour_1x_filtered \
         proof_threshold_1x_unfiltered proof_threshold_1x_filtered \
  --model "ESM2-8M, 539 proteins"
```

## Scope of what is reported

The complete four-arm grid is ESM2-8M over 539 proteins. The ESM2-150M baseline
(1{,}512 proteins) completed and is reported; its augmented arms do not exist, because
five free-tier Colab sessions were reclaimed mid-run. `notes/claims.md` records every
pre-registered prediction and its outcome, including the one the data falsified.
