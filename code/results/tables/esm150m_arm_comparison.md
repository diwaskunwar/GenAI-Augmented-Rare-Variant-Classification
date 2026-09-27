# Arm comparison (per_protein_logreg_combo)

## AUROC by sparsity tier

| arm                             |   ultra_sparse |   sparse |    all |   macro_per_protein |
|:--------------------------------|---------------:|---------:|-------:|--------------------:|
| esm150m_baseline_full           |         0.6840 |   0.8377 | 0.7859 |              0.6886 |
| esm150m_neighbour_1x_filtered   |         0.6977 |   0.8350 | 0.7924 |              0.6835 |
| esm150m_neighbour_1x_unfiltered |         0.7256 |   0.8367 | 0.8058 |              0.6778 |
| esm150m_threshold_1x_filtered   |         0.6942 |   0.8153 | 0.7751 |              0.6905 |
| esm150m_threshold_1x_unfiltered |         0.7228 |   0.8202 | 0.7909 |              0.7024 |

## Change against `esm150m_baseline_full`

| arm                             |   ultra_sparse |   sparse |     all |   macro_per_protein |
|:--------------------------------|---------------:|---------:|--------:|--------------------:|
| esm150m_neighbour_1x_filtered   |        +0.0136 |  -0.0026 | +0.0065 |             -0.0050 |
| esm150m_neighbour_1x_unfiltered |        +0.0416 |  -0.0009 | +0.0199 |             -0.0108 |
| esm150m_threshold_1x_filtered   |        +0.0101 |  -0.0224 | -0.0108 |             +0.0019 |
| esm150m_threshold_1x_unfiltered |        +0.0387 |  -0.0174 | +0.0050 |             +0.0138 |

## Context: label reliability

**12.1%** of matched benchmark variants are classified inconsistently by the submitting laboratories themselves (ClinVar `conflicting classifications of pathogenicity`).

Largest absolute effect observed here: **0.0416** AUROC.

**These two numbers are not directly comparable** -- one is a fraction of variants, the other an AUROC difference, and dividing or ranking them would be a unit error. The contested fraction is reported alongside only to say how much of the test set rests on labels that clinical laboratories dispute.

The valid way to use it is a sensitivity analysis: re-evaluate every arm on a test set with the contested variants removed, and check whether the ranking of arms survives. Until that is run, an effect cannot be claimed to exceed the labelling uncertainty.

