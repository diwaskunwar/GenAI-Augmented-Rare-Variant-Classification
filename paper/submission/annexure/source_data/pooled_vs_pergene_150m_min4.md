# One classifier per gene, or one across all of them? (ESM2-150M, genes with at least 4 held-out variants)

279 genes with a defined per-gene AUROC; 1,447 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.7155 |
| pooled across genes      |                 0.8586 |
| zero-shot (untrained)    |                 0.8352 |
| cold start (gene unseen) |                 0.8648 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1431 | +0.0968 to +0.1898 | 117 | 118 | 44 | 4.9e-09 |
| pooled across genes vs zero-shot (untrained) | +0.0234 | -0.0024 to +0.0475 | 52 | 197 | 30 | 0.0483 |
| per-gene vs zero-shot (untrained) | -0.1197 | -0.1648 to -0.0740 | 47 | 123 | 109 | 2.82e-06 |
| cold start (gene unseen) vs zero-shot (untrained) | +0.0183 | -0.0146 to +0.0513 | 35 | 145 | 20 | 0.248 |
| cold start (gene unseen) vs per-gene | +0.1573 | +0.1045 to +0.2123 | 90 | 79 | 31 | 1.77e-07 |

## By sparsity tier

| tier   |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |       p |
|:-------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|--------:|
| sparse |     279 |     0.7155 |                0.8586 |                  0.8352 |                     0.8648 |              0.1431 | 4.9e-09 |

## The cold-start case

Each of 200 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **cold start (gene unseen)** (0.8648 macro per-gene AUROC).

