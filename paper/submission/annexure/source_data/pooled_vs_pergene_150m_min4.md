# One classifier per gene, or one across all of them? (ESM2-150M, genes with at least 4 held-out variants)

279 genes with a defined per-gene AUROC; 1,447 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.7155 |
| pooled across genes      |                 0.8586 |
| zero-shot (untrained)    |                 0.8352 |
| cold start (gene unseen) |                 0.8552 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1431 | +0.0991 to +0.1889 | 117 | 118 | 44 | 8.04e-09 |
| pooled across genes vs zero-shot (untrained) | +0.0234 | -0.0029 to +0.0473 | 52 | 197 | 30 | 0.0607 |
| per-gene vs zero-shot (untrained) | -0.1197 | -0.1664 to -0.0748 | 46 | 124 | 109 | 3.03e-06 |
| cold start (gene unseen) vs zero-shot (untrained) | +0.0200 | -0.0062 to +0.0449 | 49 | 199 | 31 | 0.0984 |
| cold start (gene unseen) vs per-gene | +0.1397 | +0.0922 to +0.1849 | 116 | 117 | 46 | 2.23e-08 |

## By sparsity tier

| tier   |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |     p |
|:-------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|------:|
| sparse |     279 |     0.7155 |                0.8586 |                  0.8352 |                     0.8552 |              0.1431 | 8e-09 |

## The cold-start case

Each of 279 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **pooled across genes** (0.8586 macro per-gene AUROC).

That changes the recommendation this paper can make. If a single classifier fitted across every gene beats one fitted per gene, the answer to having a dozen labelled variants in a rare-disease gene is not to synthesise more of them -- it is to use the variants that already exist in other genes. That requires no generative model and invents no labels, which is precisely the step this study found to be the failure point.

The per-gene estimator remains the right description of current laboratory practice, and it is the configuration augmentation is aimed at. The point is that the configuration itself, not the amount of data in it, is what limits accuracy here.

