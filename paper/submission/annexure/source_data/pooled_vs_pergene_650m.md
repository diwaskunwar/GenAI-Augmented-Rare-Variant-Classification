# One classifier per gene, or one across all of them? (ESM2-650M)

1,003 genes with a defined per-gene AUROC; 3,842 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.693  |
| pooled across genes      |                 0.8971 |
| zero-shot (untrained)    |                 0.8863 |
| cold start (gene unseen) |                 0.8869 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.2041 | +0.1763 to +0.2330 | 351 | 578 | 74 | 5.12e-35 |
| pooled across genes vs zero-shot (untrained) | +0.0108 | -0.0047 to +0.0249 | 72 | 871 | 60 | 0.167 |
| per-gene vs zero-shot (untrained) | -0.1933 | -0.2229 to -0.1637 | 90 | 564 | 349 | 6.57e-31 |
| cold start (gene unseen) vs zero-shot (untrained) | +0.0203 | -0.0111 to +0.0506 | 27 | 258 | 15 | 0.2 |
| cold start (gene unseen) vs per-gene | +0.2123 | +0.1639 to +0.2615 | 107 | 177 | 16 | 3.2e-13 |

## By sparsity tier

| tier         |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |       p |
|:-------------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|--------:|
| ultra_sparse |     424 |     0.6686 |                0.8998 |                  0.8939 |                     0.8547 |              0.2311 | 8.2e-15 |
| sparse       |     579 |     0.7109 |                0.8951 |                  0.8808 |                     0.9075 |              0.1843 | 8.8e-23 |

## The cold-start case

Each of 300 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **pooled across genes** (0.8971 macro per-gene AUROC).

That changes the recommendation this paper can make. If a single classifier fitted across every gene beats one fitted per gene, the answer to having a dozen labelled variants in a rare-disease gene is not to synthesise more of them -- it is to use the variants that already exist in other genes. That requires no generative model and invents no labels, which is precisely the step this study found to be the failure point.

The per-gene estimator remains the right description of current laboratory practice, and it is the configuration augmentation is aimed at. The point is that the configuration itself, not the amount of data in it, is what limits accuracy here.

