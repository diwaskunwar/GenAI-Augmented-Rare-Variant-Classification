# The Label, Not the Sequence

Code, data preparation and manuscript for a study of **where generative data augmentation
fails in rare-variant pathogenicity classification**.

Authors: **Diwas Kunwar** and **Pushkar Niroula** (artificial intelligence engineering),
**Anil Bhusal** (pharmaceutical sciences, B.Pharm).
Who is doing what, and what is still open: [`COLLABORATION.md`](COLLABORATION.md).
Manuscript: [`paper/build/`](paper/build) (PDF and DOCX). Licence: MIT (code); see
[`NOTICE.md`](NOTICE.md) for the data and model terms.

---

## The question

Clinical laboratories return a *variant of uncertain significance* more often than a
diagnosis in rare disease genes, and the obstacle is labelled data. In ProteinGym's
clinical benchmark the median protein carries **14** classified variants; ClinVar holds
**626,880** uncertain ones in the same proteins.

Generative protein language models look like a way out: synthesise more training
variants. The objection usually raised is that such models hallucinate implausible
sequences.

We find the objection points at the wrong half of the pipeline.

## The finding

A synthetic variant has no observed label, so a rule has to invent one — and unlike a
sequence, an invented label leaves nothing to inspect.

We isolated that step: two labelling policies applied to generated variants whose
sequences, embeddings and zero-shot scores were verified **bit-for-bit identical**.

| | |
|---|---|
| Label disagreement between policies | **49.9%** on the same molecules |
| Downstream effect | **+0.0637** vs **+0.0045** AUROC (ultra-sparse tier) |
| Plausibility filtering | reduced the benefit; never rescued a harmful arm |
| Benchmark labels disputed between labs | **12.1%** of matched variants |

Training a classifier on a dozen examples also turned out worse than not training one:
at ESM2-150M the untrained zero-shot score reached 0.8256 macro-AUROC against 0.6876 for
the per-protein supervised model. Scaling the encoder widened that gap rather than
closing it.

## Reproducing

```bash
# 1. environment (uv; exact versions pinned in uv.lock)
cd code && uv sync

# 2. data (~818 MB; checksums in code/data/MANIFEST.md)
bash scripts/download_data.sh

# 3. CPU stages: splits, ClinVar cross-check, statistics, tests
bash scripts/run_pipeline.sh

# 4. GPU stages on free Colab
bash ../train/launch.sh
```

Nothing regenerable is committed. A fresh clone is ~6 MB; the working tree reaches
~2.8 GB once data and environments are built.

## Layout

```
code/      pipeline + 69 tests that need no model weights and no network
  scripts/     download, splits, ClinVar cross-check, figures, sensitivity analysis
  models/      ESM2 features, training and evaluation
  generation/  synthesis and plausibility filters
  results/     metric tables and the figures the manuscript is built from
train/     launcher driving the GPU stages on free Colab
paper/     LaTeX sources, generated tables and figures, built PDF and DOCX
```

`bash paper/build.sh` rebuilds both documents. Result tables and figures are generated
from the metric files rather than transcribed, so re-running the pipeline updates the
manuscript.

## Status

Complete and reported: the four-arm grid at ESM2-8M over 539 proteins, the ESM2-150M
baseline over 1,512 proteins, the ClinVar reliability analysis, and the
contested-label sensitivity check.

Not done, and stated as such in the manuscript:

1. **The augmentation grid at ESM2-150M.** Five free Colab sessions were reclaimed
   mid-run, one after four hours. Only the baseline completed at that scale, so the
   reported effect sizes come from the smallest model in the family. Their *direction*
   was reproduced independently at two scales on two machines.
2. **The ratio sweep.** Only 1x was run; the 5x arms need roughly five times the
   synthetic feature extraction and no session survived long enough.
3. **Evo** is referenced but unused; all generation and scoring is ESM2.
4. **The conservation filter** is specified but unimplemented (needs the MSA download).

Before submission: ORCIDs for all three authors, and each author confirming their own
line in the contributions statement. Both are tracked in
[`COLLABORATION.md`](COLLABORATION.md), along with the work that would most strengthen
the paper.
