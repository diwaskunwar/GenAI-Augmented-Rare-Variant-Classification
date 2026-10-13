# One classifier per gene, or one across all of them? (ESM2-8M, genes with at least 4 held-out variants)

94 genes with a defined per-gene AUROC; 858 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.5772 |
| pooled across genes      |                 0.7069 |
| zero-shot (untrained)    |                 0.6635 |
| cold start (gene unseen) |                 0.7025 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1297 | +0.0399 to +0.2154 | 51 | 15 | 28 | 0.00427 |
| pooled across genes vs zero-shot (untrained) | +0.0433 | -0.0138 to +0.0982 | 39 | 27 | 28 | 0.148 |
| per-gene vs zero-shot (untrained) | -0.0864 | -0.1783 to +0.0036 | 34 | 15 | 45 | 0.0748 |
| cold start (gene unseen) vs zero-shot (untrained) | +0.0390 | -0.0138 to +0.0924 | 38 | 28 | 28 | 0.247 |
| cold start (gene unseen) vs per-gene | +0.1253 | +0.0305 to +0.2172 | 51 | 14 | 29 | 0.00638 |

## By sparsity tier

| tier   |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |     p |
|:-------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|------:|
| sparse |      47 |     0.5142 |                0.6908 |                  0.6791 |                     0.6917 |              0.1766 | 0.014 |

## The cold-start case

Each of 94 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **pooled across genes** (0.7069 macro per-gene AUROC).

That changes the recommendation this paper can make. If a single classifier fitted across every gene beats one fitted per gene, the answer to having a dozen labelled variants in a rare-disease gene is not to synthesise more of them -- it is to use the variants that already exist in other genes. That requires no generative model and invents no labels, which is precisely the step this study found to be the failure point.

The per-gene estimator remains the right description of current laboratory practice, and it is the configuration augmentation is aimed at. The point is that the configuration itself, not the amount of data in it, is what limits accuracy here.

