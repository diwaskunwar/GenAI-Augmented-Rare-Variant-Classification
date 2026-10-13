# One classifier per gene, or one across all of them? (ESM2-8M)

355 genes with a defined per-gene AUROC; 1,665 test variants.

Macro per-gene AUROC:

|                          |   macro per-gene AUROC |
|:-------------------------|-----------------------:|
| per-gene                 |                 0.5965 |
| pooled across genes      |                 0.721  |
| zero-shot (untrained)    |                 0.6743 |
| cold start (gene unseen) |                 0.7252 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1245 | +0.0635 to +0.1890 | 134 | 148 | 73 | 0.00014 |
| pooled across genes vs zero-shot (untrained) | +0.0467 | +0.0031 to +0.0913 | 80 | 217 | 58 | 0.0483 |
| per-gene vs zero-shot (untrained) | -0.0778 | -0.1427 to -0.0188 | 83 | 149 | 123 | 0.0221 |
| cold start (gene unseen) vs zero-shot (untrained) | +0.0446 | -0.0209 to +0.1156 | 24 | 78 | 18 | 0.288 |
| cold start (gene unseen) vs per-gene | +0.1345 | +0.0345 to +0.2298 | 43 | 52 | 25 | 0.0132 |

## By sparsity tier

| tier         |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   cold start (gene unseen) |   pooled - per-gene |       p |
|:-------------|--------:|-----------:|----------------------:|------------------------:|---------------------------:|--------------------:|--------:|
| ultra_sparse |     187 |     0.623  |                0.7299 |                  0.6444 |                     0.7302 |              0.107  | 0.029   |
| sparse       |     121 |     0.5386 |                0.7063 |                  0.7307 |                     0.7374 |              0.1678 | 0.00046 |

## The cold-start case

Each of 120 sampled genes was scored by a classifier fitted on every *other* gene, so the gene contributed no labels of its own. This is the situation a newly implicated rare-disease gene is in, and it is the one case augmentation cannot address at all: with nothing to augment, there is nothing to generate from.

## What this means

The best estimator here is **cold start (gene unseen)** (0.7252 macro per-gene AUROC).

