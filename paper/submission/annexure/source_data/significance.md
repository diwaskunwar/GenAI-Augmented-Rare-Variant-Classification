# Effect sizes with uncertainty

5 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                     | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                | all          |       0.7373 |    0.0000 |  0.7108 |  0.7618 |       nan      |            0 |  nan      |
| baseline                | ultra_sparse |       0.6110 |    0.0000 |  0.5706 |  0.6478 |       nan      |            0 |  nan      |
| baseline                | sparse       |       0.7443 |    0.0000 |  0.7016 |  0.7844 |       nan      |            0 |  nan      |
| neighbour_1x_unfiltered | all          |       0.7736 |    0.0000 |  0.7484 |  0.8001 |        -0.0190 |           87 |    0.3765 |
| neighbour_1x_unfiltered | ultra_sparse |       0.6747 |    0.0000 |  0.6354 |  0.7114 |        -0.0241 |           49 |    0.5480 |
| neighbour_1x_unfiltered | sparse       |       0.7373 |    0.0000 |  0.6936 |  0.7805 |        -0.0185 |           38 |    0.4760 |
| neighbour_1x_filtered   | all          |       0.7497 |    0.0000 |  0.7233 |  0.7739 |        -0.0333 |           66 |    0.0740 |
| neighbour_1x_filtered   | ultra_sparse |       0.6389 |    0.0000 |  0.5992 |  0.6793 |        -0.0401 |           35 |    0.2651 |
| neighbour_1x_filtered   | sparse       |       0.7321 |    0.0000 |  0.6903 |  0.7730 |        -0.0357 |           31 |    0.1603 |
| threshold_1x_unfiltered | all          |       0.7490 |    0.0000 |  0.7258 |  0.7729 |         0.0192 |          107 |    0.5409 |
| threshold_1x_unfiltered | ultra_sparse |       0.6155 |    0.0000 |  0.5774 |  0.6573 |        -0.0214 |           57 |    0.6642 |
| threshold_1x_unfiltered | sparse       |       0.7033 |    0.0000 |  0.6632 |  0.7448 |         0.0893 |           50 |    0.0103 |
| threshold_1x_filtered   | all          |       0.7309 |    0.0000 |  0.7016 |  0.7592 |         0.0141 |           94 |    0.4967 |
| threshold_1x_filtered   | ultra_sparse |       0.5993 |    0.0000 |  0.5573 |  0.6394 |        -0.0160 |           49 |    0.8382 |
| threshold_1x_filtered   | sparse       |       0.7004 |    0.0000 |  0.6557 |  0.7388 |         0.0661 |           45 |    0.0370 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `neighbour_1x_unfiltered` / `all`: mean per-protein change -0.0190 over 87 proteins, p = 0.376 --- **NOT distinguishable from noise**.
- `neighbour_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0241 over 49 proteins, p = 0.548 --- **NOT distinguishable from noise**.
- `neighbour_1x_unfiltered` / `sparse`: mean per-protein change -0.0185 over 38 proteins, p = 0.476 --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `all`: mean per-protein change -0.0333 over 66 proteins, p = 0.074 --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0401 over 35 proteins, p = 0.265 --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `sparse`: mean per-protein change -0.0357 over 31 proteins, p = 0.16 --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `all`: mean per-protein change +0.0192 over 107 proteins, p = 0.541 --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0214 over 57 proteins, p = 0.664 --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `sparse`: mean per-protein change +0.0893 over 50 proteins, p = 0.0103 --- **distinguishable from noise**.
- `threshold_1x_filtered` / `all`: mean per-protein change +0.0141 over 94 proteins, p = 0.497 --- **NOT distinguishable from noise**.
- `threshold_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0160 over 49 proteins, p = 0.838 --- **NOT distinguishable from noise**.
- `threshold_1x_filtered` / `sparse`: mean per-protein change +0.0661 over 45 proteins, p = 0.037 --- **distinguishable from noise**.

