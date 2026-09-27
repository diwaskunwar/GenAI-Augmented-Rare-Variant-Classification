# Deploying the classifiers on real variants of uncertain significance

**27,794** ClinVar VUS across **1,419** proteins, scored by a per-gene classifier. These variants carry no label, so nothing here is an accuracy measurement. What can be measured is whether augmentation changes the output a laboratory would receive.

| arm                     |   n_vus |   n_proteins |   untrained_fallback |   zero_shot_affinity |   called_pathogenic |   rank_agreement |   rank_agreement_q25 |   top_set_overlap |   top_set_overlap_mean |   flips_to_pathogenic |   flips_to_benign |   flip_rate |
|:------------------------|--------:|-------------:|---------------------:|---------------------:|--------------------:|-----------------:|---------------------:|------------------:|-----------------------:|----------------------:|------------------:|------------:|
| baseline                |   27794 |         1419 |                    0 |               0.2000 |              0.3689 |         nan      |             nan      |          nan      |               nan      |              nan      |          nan      |    nan      |
| neighbour_1x_unfiltered |   27794 |         1419 |                    0 |               0.2150 |              0.3549 |           0.8466 |               0.6797 |            0.6000 |                 0.5699 |             1633.0000 |         2021.0000 |      0.1315 |
| neighbour_1x_filtered   |   27794 |         1419 |                    0 |               0.1940 |              0.3669 |           0.9128 |               0.8030 |            0.6000 |                 0.6843 |             1189.0000 |         1242.0000 |      0.0875 |
| threshold_1x_unfiltered |   27794 |         1419 |                    0 |               0.3278 |              0.2492 |           0.7502 |               0.4959 |            0.6000 |                 0.5004 |             1404.0000 |         4731.0000 |      0.2207 |
| threshold_1x_filtered   |   27794 |         1419 |                    0 |               0.2549 |              0.2951 |           0.8548 |               0.6470 |            0.6000 |                 0.5991 |             1106.0000 |         3156.0000 |      0.1533 |

## Does augmentation change the ranking?

- **`neighbour_1x_unfiltered`** — within-gene rank agreement with baseline 0.847 (IQR 0.680-0.922, n=1414); overlap of each gene's top 20% mean 0.570, 0.600 (IQR 0.333-0.600, n=1415). 1,633 VUS cross the threshold toward pathogenic and 2,021 toward benign (13.1% of the set).
- **`neighbour_1x_filtered`** — within-gene rank agreement with baseline 0.913 (IQR 0.803-0.968, n=1414); overlap of each gene's top 20% mean 0.684, 0.600 (IQR 0.600-1.000, n=1415). 1,189 VUS cross the threshold toward pathogenic and 1,242 toward benign (8.7% of the set).
- **`threshold_1x_unfiltered`** — within-gene rank agreement with baseline 0.750 (IQR 0.496-0.896, n=1414); overlap of each gene's top 20% mean 0.500, 0.600 (IQR 0.333-0.600, n=1415). 1,404 VUS cross the threshold toward pathogenic and 4,731 toward benign (22.1% of the set).
- **`threshold_1x_filtered`** — within-gene rank agreement with baseline 0.855 (IQR 0.647-0.955, n=1414); overlap of each gene's top 20% mean 0.599, 0.600 (IQR 0.333-1.000, n=1415). 1,106 VUS cross the threshold toward pathogenic and 3,156 toward benign (15.3% of the set).

A rank agreement well below 1 with no accuracy benefit in the held-out results is the uncomfortable combination: the augmented model reorders real clinical variants without evidence that the new order is better.

## Affinity with the untrained model

`zero_shot_affinity` is the median within-gene Spearman correlation between an arm's scores and the untrained ESM2 zero-shot score. It says how much of each model's ordering is inherited from the language model rather than learned from the labels.

- `neighbour_1x_unfiltered`: 0.215 against the baseline's 0.200 — augmentation moves the ranking toward the untrained prior.
- `neighbour_1x_filtered`: 0.194 against the baseline's 0.200 — augmentation moves the ranking away from the untrained prior.
- `threshold_1x_unfiltered`: 0.328 against the baseline's 0.200 — augmentation moves the ranking toward the untrained prior.
- `threshold_1x_filtered`: 0.255 against the baseline's 0.200 — augmentation moves the ranking toward the untrained prior.

## Genes whose ranking moves most

Low agreement means augmentation rewrites that gene's VUS ordering. These are where a clinical reviewer should look first.

| arm                     | gene   | tier         |   rank_agreement |
|:------------------------|:-------|:-------------|-----------------:|
| neighbour_1x_unfiltered | PEX26  | ultra_sparse |           -0.711 |
| neighbour_1x_unfiltered | SGO1   | ultra_sparse |           -0.700 |
| threshold_1x_unfiltered | SGO1   | ultra_sparse |           -0.700 |
| neighbour_1x_unfiltered | TBX6   | ultra_sparse |           -0.538 |
| threshold_1x_unfiltered | PIGS   | ultra_sparse |           -0.516 |
| neighbour_1x_unfiltered | PIGS   | ultra_sparse |           -0.516 |
| threshold_1x_unfiltered | PGAP2  | ultra_sparse |           -0.500 |
| threshold_1x_unfiltered | ZNF148 | ultra_sparse |           -0.492 |
| threshold_1x_unfiltered | DDR2   | ultra_sparse |           -0.459 |
| neighbour_1x_unfiltered | CYP2R1 | ultra_sparse |           -0.440 |
| neighbour_1x_filtered   | CYP2R1 | ultra_sparse |           -0.440 |
| threshold_1x_unfiltered | TRMT1  | ultra_sparse |           -0.424 |

## By ClinVar review status

|   stars |     n |   zero_shot |   baseline |   neighbour_1x_unfiltered |   neighbour_1x_filtered |   threshold_1x_unfiltered |   threshold_1x_filtered |
|--------:|------:|------------:|-----------:|--------------------------:|------------------------:|--------------------------:|------------------------:|
|       0 |   673 |      2.3265 |     0.4917 |                    0.4843 |                  0.4985 |                    0.3759 |                  0.4174 |
|       1 | 21858 |      1.9264 |     0.4119 |                    0.395  |                  0.4029 |                    0.3268 |                  0.3563 |
|       2 |  5231 |      1.8183 |     0.4115 |                    0.3953 |                  0.405  |                    0.3233 |                  0.3553 |
|       3 |    32 |      4.0971 |     0.6972 |                    0.7069 |                  0.7111 |                    0.5848 |                  0.6273 |

Review status runs 0 (no assertion criteria) to 4 (practice guideline). A VUS reviewed by an expert panel is uncertain on purpose rather than for want of attention, so a model that scores those the same way it scores thinly-reviewed variants is not distinguishing the two situations.

## The variants that move most

Individual variants whose score changes most between the baseline and an augmented arm. This is the table a clinical reviewer can act on: a gene-level figure says where to look, and this says what to look at. The full list of 200 per arm is in `vus_top_movers.csv`.

| arm                     | gene    | mutant   |   VariationID |   stars |   score_change | direction         |
|:------------------------|:--------|:---------|--------------:|--------:|---------------:|:------------------|
| neighbour_1x_unfiltered | PIGC    | R294M    |       3254725 |       1 |         0.9813 | toward pathogenic |
| neighbour_1x_unfiltered | TBX19   | N347S    |       3324850 |       1 |         0.9729 | toward pathogenic |
| neighbour_1x_unfiltered | CRTAP   | F129L    |        947335 |       1 |        -0.9661 | toward benign     |
| neighbour_1x_unfiltered | PIGC    | H83Y     |       2076874 |       1 |        -0.9486 | toward benign     |
| neighbour_1x_unfiltered | PIGC    | P5T      |       3306477 |       1 |        -0.9463 | toward benign     |
| neighbour_1x_unfiltered | LRTOMT  | H231R    |       1923104 |       1 |        -0.9429 | toward benign     |
| neighbour_1x_unfiltered | BNC1    | T639I    |       4214613 |       1 |         0.9414 | toward pathogenic |
| neighbour_1x_unfiltered | TFAP2B  | G324A    |       1305755 |       1 |        -0.9403 | toward benign     |
| neighbour_1x_unfiltered | DNAJB11 | D25Y     |       4243037 |       1 |         0.9381 | toward pathogenic |
| neighbour_1x_unfiltered | PIGC    | R116W    |       4136532 |       1 |        -0.9377 | toward benign     |
| neighbour_1x_unfiltered | SCN1B   | V216M    |       2625080 |       1 |        -0.9355 | toward benign     |
| neighbour_1x_unfiltered | PEX2    | Y121C    |       2056206 |       1 |        -0.9354 | toward benign     |
| neighbour_1x_unfiltered | SLC1A1  | C158G    |        912379 |       1 |         0.9302 | toward pathogenic |
| neighbour_1x_unfiltered | ANTXR1  | T530I    |       3875564 |       1 |        -0.9265 | toward benign     |
| neighbour_1x_unfiltered | RPL5    | T143A    |       2726991 |       1 |        -0.9248 | toward benign     |

## Caveats

- The decision threshold is 0.5, which is arbitrary: these are class-weighted logistic regressions and no clinical operating point has been calibrated. Flip *counts* therefore indicate magnitude of change, not misclassification.
- Proteins longer than the ESM2 context limit are excluded, which is a large share of the pool. See `data/processed/vus_input.json` for the attrition.
- No ground truth exists for these variants. Nothing here should be read as an accuracy result.

