# One classifier per gene, or one across all of them? (ESM2-8M)

355 genes with a defined per-gene AUROC; 1,665 test variants.

Macro per-gene AUROC:

|                       |   macro per-gene AUROC |
|:----------------------|-----------------------:|
| per-gene              |                 0.5965 |
| pooled across genes   |                 0.721  |
| zero-shot (untrained) |                 0.6743 |

## Paired tests over genes

| comparison | mean difference | 95% CI | better | tied | worse | p |
|---|---|---|---|---|---|---|
| pooled across genes vs per-gene | +0.1245 | +0.0591 to +0.1873 | 134 | 148 | 73 | 0.00014 |
| pooled across genes vs zero-shot (untrained) | +0.0467 | +0.0017 to +0.0897 | 80 | 217 | 58 | 0.0483 |
| per-gene vs zero-shot (untrained) | -0.0778 | -0.1418 to -0.0180 | 83 | 149 | 123 | 0.0221 |

## By sparsity tier

| tier         |   genes |   per-gene |   pooled across genes |   zero-shot (untrained) |   pooled - per-gene |       p |
|:-------------|--------:|-----------:|----------------------:|------------------------:|--------------------:|--------:|
| ultra_sparse |     187 |     0.623  |                0.7299 |                  0.6444 |              0.107  | 0.029   |
| sparse       |     121 |     0.5386 |                0.7063 |                  0.7307 |              0.1678 | 0.00046 |

## What this means

The best estimator here is **pooled across genes** (0.7210 macro per-gene AUROC).

That changes the recommendation this paper can make. If a single classifier fitted across every gene beats one fitted per gene, the answer to having a dozen labelled variants in a rare-disease gene is not to synthesise more of them -- it is to use the variants that already exist in other genes. That requires no generative model and invents no labels, which is precisely the step this study found to be the failure point.

The per-gene estimator remains the right description of current laboratory practice, and it is the configuration augmentation is aimed at. The point is that the configuration itself, not the amount of data in it, is what limits accuracy here.

