# Effect sizes with uncertainty

3 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                              | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:---------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                         | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |            0 |  nan      |
| baseline                         | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |            0 |  nan      |
| baseline                         | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |            0 |  nan      |
| esm150m_neighbour_1x_unfiltered  | all          |       0.8058 |    0.0000 |  0.7939 |  0.8171 |        -0.0098 |          256 |    0.4577 |
| esm150m_neighbour_1x_unfiltered  | ultra_sparse |       0.7256 |    0.0000 |  0.7019 |  0.7466 |        -0.0142 |           86 |    0.5127 |
| esm150m_neighbour_1x_unfiltered  | sparse       |       0.8367 |    0.0000 |  0.8236 |  0.8488 |        -0.0066 |          170 |    0.6368 |
| esm150m_neighbour_20x_unfiltered | all          |       0.8089 |    0.0000 |  0.7977 |  0.8199 |         0.0083 |          302 |    0.5075 |
| esm150m_neighbour_20x_unfiltered | ultra_sparse |       0.7330 |    0.0000 |  0.7092 |  0.7539 |         0.0165 |           97 |    0.4679 |
| esm150m_neighbour_20x_unfiltered | sparse       |       0.8391 |    0.0000 |  0.8258 |  0.8519 |         0.0022 |          205 |    0.9548 |
| esm150m_neighbour_20x_filtered   | all          |       0.8081 |    0.0000 |  0.7973 |  0.8188 |         0.0065 |          298 |    0.6237 |
| esm150m_neighbour_20x_filtered   | ultra_sparse |       0.7303 |    0.0000 |  0.7102 |  0.7502 |         0.0118 |           95 |    0.6002 |
| esm150m_neighbour_20x_filtered   | sparse       |       0.8390 |    0.0000 |  0.8262 |  0.8515 |         0.0026 |          203 |    0.9842 |
| esm150m_neighbour_5x_unfiltered  | all          |       0.8065 |    0.0000 |  0.7926 |  0.8221 |        -0.0010 |          300 |    0.9262 |
| esm150m_neighbour_5x_unfiltered  | ultra_sparse |       0.7277 |    0.0000 |  0.7047 |  0.7518 |        -0.0118 |           99 |    0.6042 |
| esm150m_neighbour_5x_unfiltered  | sparse       |       0.8384 |    0.0000 |  0.8259 |  0.8516 |         0.0070 |          201 |    0.6478 |
| esm150m_neighbour_5x_filtered    | all          |       0.8036 |    0.0000 |  0.7914 |  0.8141 |        -0.0027 |          275 |    0.8031 |
| esm150m_neighbour_5x_filtered    | ultra_sparse |       0.7214 |    0.0000 |  0.6974 |  0.7442 |        -0.0130 |           87 |    0.5122 |
| esm150m_neighbour_5x_filtered    | sparse       |       0.8382 |    0.0000 |  0.8244 |  0.8506 |         0.0048 |          188 |    0.8495 |
| esm150m_threshold_1x_unfiltered  | all          |       0.7909 |    0.0000 |  0.7782 |  0.8036 |         0.0148 |          285 |    0.2179 |
| esm150m_threshold_1x_unfiltered  | ultra_sparse |       0.7228 |    0.0000 |  0.6989 |  0.7480 |         0.0012 |          104 |    0.9230 |
| esm150m_threshold_1x_unfiltered  | sparse       |       0.8202 |    0.0000 |  0.8026 |  0.8376 |         0.0248 |          181 |    0.0354 |
| esm150m_threshold_20x_unfiltered | all          |       0.7643 |    0.0000 |  0.7497 |  0.7799 |         0.0622 |          406 |    0.0001 |
| esm150m_threshold_20x_unfiltered | ultra_sparse |       0.7034 |    0.0000 |  0.6776 |  0.7264 |         0.0814 |          144 |    0.0043 |
| esm150m_threshold_20x_unfiltered | sparse       |       0.7912 |    0.0000 |  0.7682 |  0.8096 |         0.0482 |          262 |    0.0078 |
| esm150m_threshold_20x_filtered   | all          |       0.7626 |    0.0000 |  0.7468 |  0.7777 |         0.0540 |          390 |    0.0004 |
| esm150m_threshold_20x_filtered   | ultra_sparse |       0.7022 |    0.0000 |  0.6743 |  0.7260 |         0.0601 |          126 |    0.0228 |
| esm150m_threshold_20x_filtered   | sparse       |       0.7886 |    0.0000 |  0.7682 |  0.8072 |         0.0495 |          264 |    0.0068 |
| esm150m_threshold_5x_unfiltered  | all          |       0.7713 |    0.0000 |  0.7572 |  0.7834 |         0.0398 |          360 |    0.0078 |
| esm150m_threshold_5x_unfiltered  | ultra_sparse |       0.7094 |    0.0000 |  0.6828 |  0.7328 |         0.0472 |          122 |    0.0633 |
| esm150m_threshold_5x_unfiltered  | sparse       |       0.7982 |    0.0000 |  0.7778 |  0.8164 |         0.0344 |          238 |    0.0503 |
| esm150m_threshold_5x_filtered    | all          |       0.7669 |    0.0000 |  0.7529 |  0.7809 |         0.0235 |          342 |    0.1078 |
| esm150m_threshold_5x_filtered    | ultra_sparse |       0.7050 |    0.0000 |  0.6796 |  0.7265 |         0.0118 |          109 |    0.6256 |
| esm150m_threshold_5x_filtered    | sparse       |       0.7952 |    0.0000 |  0.7748 |  0.8133 |         0.0321 |          233 |    0.0771 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_neighbour_1x_unfiltered` / `all`: mean per-protein change -0.0098 over 256 proteins, p = 0.458 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0142 over 86 proteins, p = 0.513 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_unfiltered` / `sparse`: mean per-protein change -0.0066 over 170 proteins, p = 0.637 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `all`: mean per-protein change +0.0083 over 302 proteins, p = 0.508 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0165 over 97 proteins, p = 0.468 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `sparse`: mean per-protein change +0.0022 over 205 proteins, p = 0.955 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `all`: mean per-protein change +0.0065 over 298 proteins, p = 0.624 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0118 over 95 proteins, p = 0.6 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `sparse`: mean per-protein change +0.0026 over 203 proteins, p = 0.984 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `all`: mean per-protein change -0.0010 over 300 proteins, p = 0.926 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0118 over 99 proteins, p = 0.604 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `sparse`: mean per-protein change +0.0070 over 201 proteins, p = 0.648 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `all`: mean per-protein change -0.0027 over 275 proteins, p = 0.803 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0130 over 87 proteins, p = 0.512 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `sparse`: mean per-protein change +0.0048 over 188 proteins, p = 0.849 --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `all`: mean per-protein change +0.0148 over 285 proteins, p = 0.218 --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0012 over 104 proteins, p = 0.923 --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `sparse`: mean per-protein change +0.0248 over 181 proteins, p = 0.0354 --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0622 over 406 proteins, p = 9.59e-05 --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0814 over 144 proteins, p = 0.00428 --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0482 over 262 proteins, p = 0.00783 --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `all`: mean per-protein change +0.0540 over 390 proteins, p = 0.000448 --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0601 over 126 proteins, p = 0.0228 --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `sparse`: mean per-protein change +0.0495 over 264 proteins, p = 0.00684 --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0398 over 360 proteins, p = 0.00778 --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0472 over 122 proteins, p = 0.0633 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 over 238 proteins, p = 0.0503 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `all`: mean per-protein change +0.0235 over 342 proteins, p = 0.108 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change +0.0118 over 109 proteins, p = 0.626 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0321 over 233 proteins, p = 0.0771 --- **NOT distinguishable from noise**.

