# Effect sizes with uncertainty

2 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                     | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |            0 |  nan      |
| baseline                | ultra_sparse |       0.6840 |    0.0000 |  0.6535 |  0.7065 |       nan      |            0 |  nan      |
| baseline                | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |            0 |  nan      |
| neighbour_1x_unfiltered | all          |       0.8058 |    0.0000 |  0.7939 |  0.8171 |        -0.0108 |          258 |    0.4289 |
| neighbour_1x_unfiltered | ultra_sparse |       0.7256 |    0.0000 |  0.7019 |  0.7466 |        -0.0165 |           88 |    0.3825 |
| neighbour_1x_unfiltered | sparse       |       0.8367 |    0.0000 |  0.8236 |  0.8488 |        -0.0066 |          170 |    0.6701 |
| neighbour_1x_filtered   | all          |       0.7924 |    0.0000 |  0.7797 |  0.8036 |        -0.0050 |          202 |    0.6000 |
| neighbour_1x_filtered   | ultra_sparse |       0.6977 |    0.0000 |  0.6715 |  0.7212 |        -0.0035 |           56 |    0.8725 |
| neighbour_1x_filtered   | sparse       |       0.8350 |    0.0000 |  0.8226 |  0.8469 |        -0.0061 |          146 |    0.4617 |
| threshold_1x_unfiltered | all          |       0.7909 |    0.0000 |  0.7791 |  0.8053 |         0.0138 |          288 |    0.2452 |
| threshold_1x_unfiltered | ultra_sparse |       0.7228 |    0.0000 |  0.7024 |  0.7454 |        -0.0012 |          107 |    0.9945 |
| threshold_1x_unfiltered | sparse       |       0.8202 |    0.0000 |  0.8037 |  0.8360 |         0.0248 |          181 |    0.0356 |
| threshold_1x_filtered   | all          |       0.7751 |    0.0000 |  0.7625 |  0.7900 |         0.0019 |          249 |    0.8150 |
| threshold_1x_filtered   | ultra_sparse |       0.6942 |    0.0000 |  0.6700 |  0.7192 |        -0.0153 |           72 |    0.3978 |
| threshold_1x_filtered   | sparse       |       0.8153 |    0.0000 |  0.7992 |  0.8315 |         0.0146 |          177 |    0.2420 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `neighbour_1x_unfiltered` / `all`: mean per-protein change -0.0108 over 258 proteins, p = 0.429 --- **NOT distinguishable from noise**.
- `neighbour_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0165 over 88 proteins, p = 0.382 --- **NOT distinguishable from noise**.
- `neighbour_1x_unfiltered` / `sparse`: mean per-protein change -0.0066 over 170 proteins, p = 0.67 --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `all`: mean per-protein change -0.0050 over 202 proteins, p = 0.6 --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0035 over 56 proteins, p = 0.872 --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `sparse`: mean per-protein change -0.0061 over 146 proteins, p = 0.462 --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `all`: mean per-protein change +0.0138 over 288 proteins, p = 0.245 --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0012 over 107 proteins, p = 0.994 --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `sparse`: mean per-protein change +0.0248 over 181 proteins, p = 0.0356 --- **distinguishable from noise**.
- `threshold_1x_filtered` / `all`: mean per-protein change +0.0019 over 249 proteins, p = 0.815 --- **NOT distinguishable from noise**.
- `threshold_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0153 over 72 proteins, p = 0.398 --- **NOT distinguishable from noise**.
- `threshold_1x_filtered` / `sparse`: mean per-protein change +0.0146 over 177 proteins, p = 0.242 --- **NOT distinguishable from noise**.

