# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                              | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_evaluable |   n_changed |   p_value |   p_pratt |
|:---------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|--------------:|------------:|----------:|----------:|
| baseline                         | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                         | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                         | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |             0 |           0 |  nan      |  nan      |
| esm150m_neighbour_1x_unfiltered  | all          |       0.8058 |    0.0000 |  0.7939 |  0.8171 |        -0.0098 |          1003 |         257 |    0.4520 |    0.1194 |
| esm150m_neighbour_1x_unfiltered  | ultra_sparse |       0.7256 |    0.0000 |  0.7019 |  0.7466 |        -0.0142 |           424 |          88 |    0.4972 |    0.5173 |
| esm150m_neighbour_1x_unfiltered  | sparse       |       0.8367 |    0.0000 |  0.8236 |  0.8488 |        -0.0066 |           579 |         169 |    0.6247 |    0.1534 |
| esm150m_neighbour_1x_filtered    | all          |       0.7924 |    0.0000 |  0.7797 |  0.8036 |        -0.0050 |          1003 |         201 |    0.5757 |    0.1021 |
| esm150m_neighbour_1x_filtered    | ultra_sparse |       0.6977 |    0.0000 |  0.6715 |  0.7212 |        -0.0035 |           424 |          56 |    0.8725 |    0.7948 |
| esm150m_neighbour_1x_filtered    | sparse       |       0.8350 |    0.0000 |  0.8226 |  0.8469 |        -0.0061 |           579 |         145 |    0.4256 |    0.0782 |
| esm150m_threshold_1x_unfiltered  | all          |       0.7909 |    0.0000 |  0.7791 |  0.8053 |         0.0148 |          1003 |         288 |    0.2187 |    0.3097 |
| esm150m_threshold_1x_unfiltered  | ultra_sparse |       0.7228 |    0.0000 |  0.7024 |  0.7454 |         0.0012 |           424 |         107 |    0.8602 |    0.9554 |
| esm150m_threshold_1x_unfiltered  | sparse       |       0.8202 |    0.0000 |  0.8037 |  0.8360 |         0.0248 |           579 |         181 |    0.0390 |    0.1440 |
| esm150m_threshold_1x_filtered    | all          |       0.7751 |    0.0000 |  0.7625 |  0.7900 |         0.0019 |          1003 |         249 |    0.8520 |    0.9327 |
| esm150m_threshold_1x_filtered    | ultra_sparse |       0.6942 |    0.0000 |  0.6700 |  0.7192 |        -0.0153 |           424 |          72 |    0.3978 |    0.4701 |
| esm150m_threshold_1x_filtered    | sparse       |       0.8153 |    0.0000 |  0.7992 |  0.8315 |         0.0146 |           579 |         177 |    0.2749 |    0.5129 |
| esm150m_neighbour_5x_unfiltered  | all          |       0.8065 |    0.0000 |  0.7938 |  0.8174 |        -0.0010 |          1003 |         302 |    0.9486 |    0.9353 |
| esm150m_neighbour_5x_unfiltered  | ultra_sparse |       0.7277 |    0.0000 |  0.7027 |  0.7499 |        -0.0118 |           424 |         102 |    0.4414 |    0.7775 |
| esm150m_neighbour_5x_unfiltered  | sparse       |       0.8384 |    0.0000 |  0.8239 |  0.8499 |         0.0070 |           579 |         200 |    0.6455 |    0.7401 |
| esm150m_neighbour_5x_filtered    | all          |       0.8036 |    0.0000 |  0.7916 |  0.8154 |        -0.0032 |          1003 |         276 |    0.7720 |    0.7226 |
| esm150m_neighbour_5x_filtered    | ultra_sparse |       0.7214 |    0.0000 |  0.6985 |  0.7479 |        -0.0142 |           424 |          89 |    0.4427 |    0.5736 |
| esm150m_neighbour_5x_filtered    | sparse       |       0.8382 |    0.0000 |  0.8263 |  0.8507 |         0.0048 |           579 |         187 |    0.8562 |    0.9851 |
| esm150m_threshold_5x_unfiltered  | all          |       0.7713 |    0.0000 |  0.7559 |  0.7871 |         0.0398 |          1003 |         364 |    0.0070 |    0.0042 |
| esm150m_threshold_5x_unfiltered  | ultra_sparse |       0.7094 |    0.0000 |  0.6860 |  0.7330 |         0.0472 |           424 |         126 |    0.0590 |    0.0698 |
| esm150m_threshold_5x_unfiltered  | sparse       |       0.7982 |    0.0000 |  0.7798 |  0.8162 |         0.0344 |           579 |         238 |    0.0459 |    0.0276 |
| esm150m_threshold_5x_filtered    | all          |       0.7669 |    0.0000 |  0.7516 |  0.7806 |         0.0230 |          1003 |         343 |    0.1053 |    0.1264 |
| esm150m_threshold_5x_filtered    | ultra_sparse |       0.7050 |    0.0000 |  0.6808 |  0.7284 |         0.0106 |           424 |         110 |    0.6225 |    0.6885 |
| esm150m_threshold_5x_filtered    | sparse       |       0.7952 |    0.0000 |  0.7776 |  0.8134 |         0.0321 |           579 |         233 |    0.0688 |    0.1016 |
| esm150m_neighbour_20x_unfiltered | all          |       0.8089 |    0.0000 |  0.7970 |  0.8202 |         0.0083 |          1003 |         304 |    0.4896 |    0.7427 |
| esm150m_neighbour_20x_unfiltered | ultra_sparse |       0.7330 |    0.0000 |  0.7092 |  0.7524 |         0.0165 |           424 |          99 |    0.5584 |    0.3870 |
| esm150m_neighbour_20x_unfiltered | sparse       |       0.8391 |    0.0000 |  0.8264 |  0.8509 |         0.0022 |           579 |         205 |    0.9538 |    0.7967 |
| esm150m_neighbour_20x_filtered   | all          |       0.8081 |    0.0000 |  0.7941 |  0.8196 |         0.0060 |          1003 |         299 |    0.6415 |    0.8882 |
| esm150m_neighbour_20x_filtered   | ultra_sparse |       0.7303 |    0.0000 |  0.7078 |  0.7519 |         0.0106 |           424 |          96 |    0.7179 |    0.5607 |
| esm150m_neighbour_20x_filtered   | sparse       |       0.8390 |    0.0000 |  0.8257 |  0.8502 |         0.0026 |           579 |         203 |    0.9847 |    0.7804 |
| esm150m_threshold_20x_unfiltered | all          |       0.7643 |    0.0000 |  0.7492 |  0.7789 |         0.0622 |          1003 |         409 |    0.0001 |    0.0000 |
| esm150m_threshold_20x_unfiltered | ultra_sparse |       0.7034 |    0.0000 |  0.6774 |  0.7264 |         0.0814 |           424 |         147 |    0.0028 |    0.0034 |
| esm150m_threshold_20x_unfiltered | sparse       |       0.7912 |    0.0000 |  0.7720 |  0.8112 |         0.0482 |           579 |         262 |    0.0080 |    0.0042 |
| esm150m_threshold_20x_filtered   | all          |       0.7626 |    0.0000 |  0.7470 |  0.7787 |         0.0535 |          1003 |         394 |    0.0005 |    0.0003 |
| esm150m_threshold_20x_filtered   | ultra_sparse |       0.7022 |    0.0000 |  0.6780 |  0.7260 |         0.0590 |           424 |         130 |    0.0175 |    0.0301 |
| esm150m_threshold_20x_filtered   | sparse       |       0.7886 |    0.0000 |  0.7687 |  0.8079 |         0.0495 |           579 |         264 |    0.0063 |    0.0040 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged ones included. `n_changed` counts the proteins whose AUROC moved: the signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with the unchanged proteins kept in the ranking.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_neighbour_1x_unfiltered` / `all`: mean per-protein change -0.0098 averaged over 1003 evaluable proteins, 257 of which changed; p = 0.452 (Pratt 0.119) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0142 averaged over 424 evaluable proteins, 88 of which changed; p = 0.497 (Pratt 0.517) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_unfiltered` / `sparse`: mean per-protein change -0.0066 averaged over 579 evaluable proteins, 169 of which changed; p = 0.625 (Pratt 0.153) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_filtered` / `all`: mean per-protein change -0.0050 averaged over 1003 evaluable proteins, 201 of which changed; p = 0.576 (Pratt 0.102) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0035 averaged over 424 evaluable proteins, 56 of which changed; p = 0.872 (Pratt 0.795) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_filtered` / `sparse`: mean per-protein change -0.0061 averaged over 579 evaluable proteins, 145 of which changed; p = 0.426 (Pratt 0.0782) --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `all`: mean per-protein change +0.0148 averaged over 1003 evaluable proteins, 288 of which changed; p = 0.219 (Pratt 0.31) --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0012 averaged over 424 evaluable proteins, 107 of which changed; p = 0.86 (Pratt 0.955) --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `sparse`: mean per-protein change +0.0248 averaged over 579 evaluable proteins, 181 of which changed; p = 0.039 (Pratt 0.144) --- **distinguishable from noise**.
- `esm150m_threshold_1x_filtered` / `all`: mean per-protein change +0.0019 averaged over 1003 evaluable proteins, 249 of which changed; p = 0.852 (Pratt 0.933) --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_filtered` / `ultra_sparse`: mean per-protein change -0.0153 averaged over 424 evaluable proteins, 72 of which changed; p = 0.398 (Pratt 0.47) --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_filtered` / `sparse`: mean per-protein change +0.0146 averaged over 579 evaluable proteins, 177 of which changed; p = 0.275 (Pratt 0.513) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `all`: mean per-protein change -0.0010 averaged over 1003 evaluable proteins, 302 of which changed; p = 0.949 (Pratt 0.935) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0118 averaged over 424 evaluable proteins, 102 of which changed; p = 0.441 (Pratt 0.778) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `sparse`: mean per-protein change +0.0070 averaged over 579 evaluable proteins, 200 of which changed; p = 0.646 (Pratt 0.74) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `all`: mean per-protein change -0.0032 averaged over 1003 evaluable proteins, 276 of which changed; p = 0.772 (Pratt 0.723) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0142 averaged over 424 evaluable proteins, 89 of which changed; p = 0.443 (Pratt 0.574) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `sparse`: mean per-protein change +0.0048 averaged over 579 evaluable proteins, 187 of which changed; p = 0.856 (Pratt 0.985) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0398 averaged over 1003 evaluable proteins, 364 of which changed; p = 0.00702 (Pratt 0.0042) --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0472 averaged over 424 evaluable proteins, 126 of which changed; p = 0.059 (Pratt 0.0698) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 averaged over 579 evaluable proteins, 238 of which changed; p = 0.0459 (Pratt 0.0276) --- **distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `all`: mean per-protein change +0.0230 averaged over 1003 evaluable proteins, 343 of which changed; p = 0.105 (Pratt 0.126) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change +0.0106 averaged over 424 evaluable proteins, 110 of which changed; p = 0.622 (Pratt 0.689) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0321 averaged over 579 evaluable proteins, 233 of which changed; p = 0.0688 (Pratt 0.102) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `all`: mean per-protein change +0.0083 averaged over 1003 evaluable proteins, 304 of which changed; p = 0.49 (Pratt 0.743) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0165 averaged over 424 evaluable proteins, 99 of which changed; p = 0.558 (Pratt 0.387) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `sparse`: mean per-protein change +0.0022 averaged over 579 evaluable proteins, 205 of which changed; p = 0.954 (Pratt 0.797) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `all`: mean per-protein change +0.0060 averaged over 1003 evaluable proteins, 299 of which changed; p = 0.642 (Pratt 0.888) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0106 averaged over 424 evaluable proteins, 96 of which changed; p = 0.718 (Pratt 0.561) --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `sparse`: mean per-protein change +0.0026 averaged over 579 evaluable proteins, 203 of which changed; p = 0.985 (Pratt 0.78) --- **NOT distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0622 averaged over 1003 evaluable proteins, 409 of which changed; p = 8.66e-05 (Pratt 4.45e-05) --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0814 averaged over 424 evaluable proteins, 147 of which changed; p = 0.0028 (Pratt 0.00336) --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0482 averaged over 579 evaluable proteins, 262 of which changed; p = 0.00803 (Pratt 0.00422) --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `all`: mean per-protein change +0.0535 averaged over 1003 evaluable proteins, 394 of which changed; p = 0.000462 (Pratt 0.00031) --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0590 averaged over 424 evaluable proteins, 130 of which changed; p = 0.0175 (Pratt 0.0301) --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `sparse`: mean per-protein change +0.0495 averaged over 579 evaluable proteins, 264 of which changed; p = 0.00633 (Pratt 0.00397) --- **distinguishable from noise**.

