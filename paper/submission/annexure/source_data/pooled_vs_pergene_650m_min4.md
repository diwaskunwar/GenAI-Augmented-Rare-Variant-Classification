# One classifier per gene, or one across all of them? (ESM2-650M, genes with at least 4 held-out variants)

279 genes with a defined per-gene AUROC; 1,447 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.7154 |
| pooled across genes      |                 0.8845 |
| zero-shot (untrained)    |                 0.887  |
| cold start (gene unseen) |                 0.8806 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1691 | +0.1268 to +0.2145 | 123 | 124 | 32 | 1.52e-11 |
| pooled across genes vs zero-shot (untrained) | -0.0025 | -0.0233 to +0.0182 | 32 | 214 | 33 | 0.869 |
| per-gene vs zero-shot (untrained) | -0.1717 | -0.2160 to -0.1285 | 36 | 120 | 123 | 1.31e-11 |
| cold start (gene unseen) vs zero-shot (untrained) | -0.0064 | -0.0266 to +0.0134 | 30 | 215 | 34 | 0.716 |
| cold start (gene unseen) vs per-gene | +0.1653 | +0.1233 to +0.2068 | 122 | 123 | 34 | 4.92e-11 |

## By sparsity tier

| tier   |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |       p |
|:-------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|--------:|
| sparse |     279 |     0.7154 |                0.8845 |                   0.887 |                     0.8806 |              0.1691 | 1.5e-11 |

## The cold-start case

Each of 279 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **zero-shot (untrained)** (0.8870 macro per-gene AUROC).

