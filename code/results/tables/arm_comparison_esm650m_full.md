# Arm comparison (per_protein_logreg_combo)

## AUROC by sparsity tier

| arm                             |   ultra_sparse |   sparse |    all |   macro_per_protein |
|:--------------------------------|---------------:|---------:|-------:|--------------------:|
| esm650m_baseline                |         0.6914 |   0.8424 | 0.7924 |              0.6960 |
| esm650m_threshold_5x_unfiltered |         0.6940 |   0.7960 | 0.7648 |              0.7158 |

## Change against `esm650m_baseline`

| arm                             |   ultra_sparse |   sparse |     all |   macro_per_protein |
|:--------------------------------|---------------:|---------:|--------:|--------------------:|
| esm650m_threshold_5x_unfiltered |        +0.0026 |  -0.0464 | -0.0276 |             +0.0198 |

