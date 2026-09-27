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
| Label disagreement between the two policies | **49.9%** at ESM2-8M, **30.6%** at ESM2-150M, on identical molecules |
| Direction of that disagreement | **81.6%** one rule calling pathogenic what the other calls benign |
| Apparent benefit, pooled across genes | **+0.0637** AUROC (ultra-sparse) |
| Same arm, measured per gene | **−0.0241**, p = 0.55, 138 of 187 genes unchanged |
| Effects surviving paired testing | 2 of 12, both in the adjacent tier |
| Benchmark labels disputed between labs | **12.1%**, resolved toward benign 67% of the time |

**We find no reliable benefit from augmentation here.** The headline gain turned out to
be an averaging artefact: pooling variants across genes flatters the method, while the
per-gene task a laboratory actually performs shows no improvement. In the sparsest tier
the median protein offers two held-out variants, so per-gene discrimination is barely
measurable at all — the scarcity that motivates augmentation is the same scarcity that
prevents assessing it.

Training on a dozen examples also proved worse than not training: at ESM2-150M the
untrained zero-shot score reached 0.8256 macro-AUROC against 0.6886 supervised. Scaling
the encoder widened that gap.

## What does work

Sharing the labelled variants that already exist in other genes. One classifier fitted
across all genes, applied to each gene's held-out variants, against one fitted per gene —
same evaluation, AUROC within each gene averaged over genes:

| estimator | ESM2-8M | ESM2-150M |
|---|---|---|
| one model per gene | 0.5965 | 0.6886 |
| no training (zero-shot) | 0.6743 | 0.8256 |
| **one model across genes** | **0.7210** | **0.8615** |
| across genes, gene unseen | 0.7252 | 0.8422 |

Paired gene by gene: **+0.173** at 150M (95% CI +0.143 to +0.202, p = 1e-25) and **+0.125**
at 8M. That is roughly twice the largest augmentation effect that survived testing
anywhere in the grid, it lands in the tier augmentation was meant to rescue, and it needs
no generative model and no manufactured labels.

The last row is the cold-start case: the model is refitted with the scored gene's own
variants removed, so that gene contributes no labels at all. It still beats the per-gene
classifier (+0.130, p = 3e-6). A gene contributing nothing is scored better than a gene
contributing its full dozen — and it is the one case augmentation cannot address in
principle, since there is nothing to generate from.

Restricted to the 279 genes with at least four held-out variants — the ones §3.5 says can
actually be evaluated — pooling gains **+0.143** over per-gene fitting (p = 5e-9) and cold
start gains **+0.157** (p = 2e-7). The advantage over the *untrained* score does not
survive that restriction (CI spans zero), so we claim only what holds: fit across genes
rather than per gene.

This is a different thing from the pooling artefact above: that one is about how scores
are *summarised*, this one about how the classifier is *fitted*. Both are measured per
gene.

The manuscript is 24 pages in submission format (1.5 spacing, continuous line numbers,
structured abstract), built to PDF and DOCX from one LaTeX source by `bash paper/build.sh`.
Every table and figure is generated from the result files rather than transcribed;
`paper/notes/numbers.md` maps each number quoted in prose to the file that produced it.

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
code/      pipeline + 133 tests that need no model weights and no network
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

Complete and reported: the four-arm grid at ESM2-8M over 539 proteins, the full ESM2-150M
baseline over 1,512 proteins, the neighbour arms repeated at ESM2-150M, the
per-gene-versus-pooled estimator comparison at both scales with its cold-start and
evaluable-gene checks, the ClinVar reliability analysis, and the contested-label
sensitivity check.

The pooling artefact reproduces at ESM2-150M: +0.0416 pooled in the sparsest tier against
−0.0165 per gene (p = 0.38). Filtering damps the effect at both scales, and no per-gene
change at ESM2-150M is distinguishable from noise.

Not done, and stated as such in the manuscript:

1. **The threshold arms at ESM2-150M.** The neighbour arms are complete at that scale and
   reproduce every qualitative finding; the threshold arms stopped when free-tier GPU
   capacity ran out mid-featurisation. Generation output is already on disk, so
   `bash train/supervise.sh` resumes at featurisation. The manuscript marks those cells
   absent rather than interpolating them, and says the policy comparison itself rests on
   the smaller model.
2. **The ratio sweep.** Only 1x was run; the 5x arms need roughly five times the
   synthetic feature extraction. Claim C4 is untested.
3. **Evo** is referenced but unused; all generation and scoring is ESM2.
4. **The conservation filter** is specified but unimplemented (needs the MSA download).
5. **Generation variance.** Effects carry paired tests and bootstrap intervals over
   proteins, but a different synthetic sample from the same policy would give a different
   arm, and that spread is not characterised.

Before submission: ORCIDs for all three authors, and each author confirming their own
line in the contributions statement. Both are tracked in
[`COLLABORATION.md`](COLLABORATION.md), along with the work that would most strengthen
the paper.
