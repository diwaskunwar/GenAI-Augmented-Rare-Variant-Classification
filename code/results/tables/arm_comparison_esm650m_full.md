# Arm comparison (per_protein_logreg_combo)

## AUROC by sparsity tier

| arm                              |   ultra_sparse |   sparse |    all |   macro_per_protein |
|:---------------------------------|---------------:|---------:|-------:|--------------------:|
| esm650m_baseline                 |         0.6914 |   0.8424 | 0.7924 |              0.6960 |
| esm650m_threshold_20x_filtered   |         0.6725 |   0.7816 | 0.7469 |              0.7071 |
| esm650m_threshold_20x_unfiltered |         0.6766 |   0.7855 | 0.7500 |              0.7187 |
| esm650m_threshold_5x_filtered    |         0.6849 |   0.7963 | 0.7610 |              0.6923 |
| esm650m_threshold_5x_unfiltered  |         0.6940 |   0.7960 | 0.7648 |              0.7158 |

## Change against `esm650m_baseline`

| arm                              |   ultra_sparse |   sparse |     all |   macro_per_protein |
|:---------------------------------|---------------:|---------:|--------:|--------------------:|
| esm650m_threshold_20x_filtered   |        -0.0189 |  -0.0608 | -0.0456 |             +0.0111 |
| esm650m_threshold_20x_unfiltered |        -0.0148 |  -0.0569 | -0.0424 |             +0.0227 |
| esm650m_threshold_5x_filtered    |        -0.0065 |  -0.0462 | -0.0314 |             -0.0037 |
| esm650m_threshold_5x_unfiltered  |        +0.0026 |  -0.0464 | -0.0276 |             +0.0198 |

