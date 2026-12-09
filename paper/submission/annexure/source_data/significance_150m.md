# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                     | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_evaluable |   n_changed |   p_value |   p_pratt |
|:------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|--------------:|------------:|----------:|----------:|
| baseline                | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |             0 |           0 |  nan      |  nan      |
| neighbour_1x_unfiltered | all          |       0.8058 |    0.0000 |  0.7939 |  0.8171 |        -0.0098 |          1003 |         257 |    0.4520 |    0.1194 |
| neighbour_1x_unfiltered | ultra_sparse |       0.7256 |    0.0000 |  0.7019 |  0.7466 |        -0.0142 |           424 |          88 |    0.4972 |    0.5173 |
| neighbour_1x_unfiltered | sparse       |       0.8367 |    0.0000 |  0.8236 |  0.8488 |        -0.0066 |           579 |         169 |    0.6247 |    0.1534 |
| neighbour_1x_filtered   | all          |       0.7924 |    0.0000 |  0.7797 |  0.8036 |        -0.0050 |          1003 |         201 |    0.5757 |    0.1021 |
| neighbour_1x_filtered   | ultra_sparse |       0.6977 |    0.0000 |  0.6715 |  0.7212 |        -0.0035 |           424 |          56 |    0.8725 |    0.7948 |
| neighbour_1x_filtered   | sparse       |       0.8350 |    0.0000 |  0.8226 |  0.8469 |        -0.0061 |           579 |         145 |    0.4256 |    0.0782 |
| threshold_1x_unfiltered | all          |       0.7909 |    0.0000 |  0.7791 |  0.8053 |         0.0148 |          1003 |         288 |    0.2187 |    0.3097 |
| threshold_1x_unfiltered | ultra_sparse |       0.7228 |    0.0000 |  0.7024 |  0.7454 |         0.0012 |           424 |         107 |    0.8602 |    0.9554 |
| threshold_1x_unfiltered | sparse       |       0.8202 |    0.0000 |  0.8037 |  0.8360 |         0.0248 |           579 |         181 |    0.0390 |    0.1440 |
| threshold_1x_filtered   | all          |       0.7751 |    0.0000 |  0.7625 |  0.7900 |         0.0019 |          1003 |         249 |    0.8520 |    0.9327 |
| threshold_1x_filtered   | ultra_sparse |       0.6942 |    0.0000 |  0.6700 |  0.7192 |        -0.0153 |           424 |          72 |    0.3978 |    0.4701 |
| threshold_1x_filtered   | sparse       |       0.8153 |    0.0000 |  0.7992 |  0.8315 |         0.0146 |           579 |         177 |    0.2749 |    0.5129 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged ones included. `n_changed` counts the proteins whose AUROC moved: the signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with the unchanged proteins kept in the ranking.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `neighbour_1x_unfiltered` / `all`: mean per-protein change -0.0098 averaged over 1003 evaluable proteins, 257 of which changed; p = 0.452 (Pratt 0.119) --- **NOT distinguishable from noise**.
- `neighbour_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0142 averaged over 424 evaluable proteins, 88 of which changed; p = 0.497 (Pratt 0.517) --- **NOT distinguishable from noise**.
- `neighbour_1x_unfiltered` / `sparse`: mean per-protein change -0.0066 averaged over 579 evaluable proteins, 169 of which changed; p = 0.625 (Pratt 0.153) --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `all`: mean per-protein change -0.0050 averaged over 1003 evaluable proteins, 201 of which changed; p = 0.576 (Pratt 0.102) --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0035 averaged over 424 evaluable proteins, 56 of which changed; p = 0.872 (Pratt 0.795) --- **NOT distinguishable from noise**.
- `neighbour_1x_filtered` / `sparse`: mean per-protein change -0.0061 averaged over 579 evaluable proteins, 145 of which changed; p = 0.426 (Pratt 0.0782) --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `all`: mean per-protein change +0.0148 averaged over 1003 evaluable proteins, 288 of which changed; p = 0.219 (Pratt 0.31) --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0012 averaged over 424 evaluable proteins, 107 of which changed; p = 0.86 (Pratt 0.955) --- **NOT distinguishable from noise**.
- `threshold_1x_unfiltered` / `sparse`: mean per-protein change +0.0248 averaged over 579 evaluable proteins, 181 of which changed; p = 0.039 (Pratt 0.144) --- **distinguishable from noise**.
- `threshold_1x_filtered` / `all`: mean per-protein change +0.0019 averaged over 1003 evaluable proteins, 249 of which changed; p = 0.852 (Pratt 0.933) --- **NOT distinguishable from noise**.
- `threshold_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0153 averaged over 424 evaluable proteins, 72 of which changed; p = 0.398 (Pratt 0.47) --- **NOT distinguishable from noise**.
- `threshold_1x_filtered` / `sparse`: mean per-protein change +0.0146 averaged over 579 evaluable proteins, 177 of which changed; p = 0.275 (Pratt 0.513) --- **NOT distinguishable from noise**.

