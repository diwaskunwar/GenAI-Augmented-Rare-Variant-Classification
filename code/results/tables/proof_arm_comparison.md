# Arm comparison (per_protein_logreg_combo)

## AUROC by sparsity tier

| arm                           |   ultra_sparse |   sparse |   moderate |   rich |    all |   macro_per_protein |
|:------------------------------|---------------:|---------:|-----------:|-------:|-------:|--------------------:|
| proof_baseline                |         0.6110 |   0.7443 |     0.7841 | 0.7488 | 0.7373 |              0.5965 |
| proof_neighbour_1x_filtered   |         0.6389 |   0.7321 |     0.7841 | 0.7488 | 0.7497 |              0.5632 |
| proof_neighbour_1x_unfiltered |         0.6747 |   0.7373 |     0.7841 | 0.7488 | 0.7736 |              0.5775 |
| proof_threshold_1x_filtered   |         0.5993 |   0.7004 |     0.7841 | 0.7488 | 0.7309 |              0.6106 |
| proof_threshold_1x_unfiltered |         0.6155 |   0.7033 |     0.7841 | 0.7488 | 0.7490 |              0.6157 |

## Change against `proof_baseline`

| arm                           |   ultra_sparse |   sparse |   moderate |    rich |     all |   macro_per_protein |
|:------------------------------|---------------:|---------:|-----------:|--------:|--------:|--------------------:|
| proof_neighbour_1x_filtered   |        +0.0279 |  -0.0122 |    +0.0000 | +0.0000 | +0.0124 |             -0.0333 |
| proof_neighbour_1x_unfiltered |        +0.0637 |  -0.0069 |    +0.0000 | +0.0000 | +0.0364 |             -0.0190 |
| proof_threshold_1x_filtered   |        -0.0117 |  -0.0439 |    +0.0000 | +0.0000 | -0.0063 |             +0.0141 |
| proof_threshold_1x_unfiltered |        +0.0045 |  -0.0410 |    +0.0000 | +0.0000 | +0.0118 |             +0.0192 |

## Context: label reliability

**12.1%** of matched benchmark variants are classified inconsistently by the submitting laboratories themselves (ClinVar `conflicting classifications of pathogenicity`).

Largest absolute effect observed here: **0.0637** AUROC.

**These two numbers are not directly comparable** -- one is a fraction of variants, the other an AUROC difference, and dividing or ranking them would be a unit error. The contested fraction is reported alongside only to say how much of the test set rests on labels that clinical laboratories dispute.

The valid way to use it is a sensitivity analysis: re-evaluate every arm on a test set with the contested variants removed, and check whether the ranking of arms survives. Until that is run, an effect cannot be claimed to exceed the labelling uncertainty.

