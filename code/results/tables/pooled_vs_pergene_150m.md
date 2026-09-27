# One classifier per gene, or one across all of them? (ESM2-150M)

1,003 genes with a defined per-gene AUROC; 3,842 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.6886 |
| pooled across genes      |                 0.8615 |
| zero-shot (untrained)    |                 0.8256 |
| cold start (gene unseen) |                 0.8422 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1729 | +0.1428 to +0.2016 | 332 | 566 | 105 | 1.04e-25 |
| pooled across genes vs zero-shot (untrained) | +0.0359 | +0.0188 to +0.0537 | 117 | 824 | 62 | 0.000117 |
| per-gene vs zero-shot (untrained) | -0.1370 | -0.1668 to -0.1066 | 128 | 564 | 311 | 7.79e-16 |
| cold start (gene unseen) vs zero-shot (untrained) | +0.0377 | +0.0026 to +0.0740 | 41 | 240 | 19 | 0.0422 |
| cold start (gene unseen) vs per-gene | +0.1296 | +0.0783 to +0.1810 | 87 | 179 | 34 | 3.44e-06 |

## By sparsity tier

| tier         |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |       p |
|:-------------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|--------:|
| ultra_sparse |     424 |     0.6557 |                0.8561 |                  0.809  |                     0.8034 |              0.2005 | 2.4e-12 |
| sparse       |     579 |     0.7127 |                0.8654 |                  0.8377 |                     0.8669 |              0.1527 | 6.4e-16 |

## The cold-start case

Each of 300 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **pooled across genes** (0.8615 macro per-gene AUROC).

That changes the recommendation this paper can make. If a single classifier fitted across every gene beats one fitted per gene, the answer to having a dozen labelled variants in a rare-disease gene is not to synthesise more of them -- it is to use the variants that already exist in other genes. That requires no generative model and invents no labels, which is precisely the step this study found to be the failure point.

The per-gene estimator remains the right description of current laboratory practice, and it is the configuration augmentation is aimed at. The point is that the configuration itself, not the amount of data in it, is what limits accuracy here.

