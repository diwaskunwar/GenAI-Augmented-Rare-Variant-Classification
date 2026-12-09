# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                              | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:---------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                         | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |            0 |  nan      |
| baseline                         | ultra_sparse |       0.6840 |    0.0000 |  0.6535 |  0.7065 |       nan      |            0 |  nan      |
| baseline                         | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |            0 |  nan      |
| esm150m_neighbour_1x_unfiltered  | all          |       0.8058 |    0.0000 |  0.7939 |  0.8171 |        -0.0108 |          257 |    0.4093 |
| esm150m_neighbour_1x_unfiltered  | ultra_sparse |       0.7256 |    0.0000 |  0.7019 |  0.7466 |        -0.0165 |           88 |    0.3825 |
| esm150m_neighbour_1x_unfiltered  | sparse       |       0.8367 |    0.0000 |  0.8236 |  0.8488 |        -0.0066 |          169 |    0.6247 |
| esm150m_threshold_1x_unfiltered  | all          |       0.7909 |    0.0000 |  0.7770 |  0.8033 |         0.0138 |          288 |    0.2530 |
| esm150m_threshold_1x_unfiltered  | ultra_sparse |       0.7228 |    0.0000 |  0.6976 |  0.7456 |        -0.0012 |          107 |    0.9945 |
| esm150m_threshold_1x_unfiltered  | sparse       |       0.8202 |    0.0000 |  0.8059 |  0.8354 |         0.0248 |          181 |    0.0390 |
| esm150m_neighbour_5x_unfiltered  | all          |       0.8065 |    0.0000 |  0.7956 |  0.8171 |        -0.0020 |          300 |    0.8770 |
| esm150m_neighbour_5x_unfiltered  | ultra_sparse |       0.7277 |    0.0000 |  0.7063 |  0.7471 |        -0.0142 |          100 |    0.4220 |
| esm150m_neighbour_5x_unfiltered  | sparse       |       0.8384 |    0.0000 |  0.8261 |  0.8504 |         0.0070 |          200 |    0.6455 |
| esm150m_neighbour_5x_filtered    | all          |       0.8036 |    0.0000 |  0.7908 |  0.8174 |        -0.0037 |          276 |    0.7419 |
| esm150m_neighbour_5x_filtered    | ultra_sparse |       0.7214 |    0.0000 |  0.6992 |  0.7461 |        -0.0153 |           89 |    0.3873 |
| esm150m_neighbour_5x_filtered    | sparse       |       0.8382 |    0.0000 |  0.8259 |  0.8521 |         0.0048 |          187 |    0.8562 |
| esm150m_threshold_5x_unfiltered  | all          |       0.7713 |    0.0000 |  0.7561 |  0.7864 |         0.0388 |          363 |    0.0088 |
| esm150m_threshold_5x_unfiltered  | ultra_sparse |       0.7094 |    0.0000 |  0.6812 |  0.7359 |         0.0448 |          125 |    0.0740 |
| esm150m_threshold_5x_unfiltered  | sparse       |       0.7982 |    0.0000 |  0.7814 |  0.8131 |         0.0344 |          238 |    0.0459 |
| esm150m_threshold_5x_filtered    | all          |       0.7669 |    0.0000 |  0.7543 |  0.7837 |         0.0225 |          343 |    0.1141 |
| esm150m_threshold_5x_filtered    | ultra_sparse |       0.7050 |    0.0000 |  0.6823 |  0.7297 |         0.0094 |          110 |    0.6893 |
| esm150m_threshold_5x_filtered    | sparse       |       0.7952 |    0.0000 |  0.7734 |  0.8162 |         0.0321 |          233 |    0.0688 |
| esm150m_neighbour_20x_unfiltered | all          |       0.8089 |    0.0000 |  0.7983 |  0.8205 |         0.0073 |          303 |    0.5437 |
| esm150m_neighbour_20x_unfiltered | ultra_sparse |       0.7330 |    0.0000 |  0.7113 |  0.7572 |         0.0142 |           98 |    0.6390 |
| esm150m_neighbour_20x_unfiltered | sparse       |       0.8391 |    0.0000 |  0.8269 |  0.8523 |         0.0022 |          205 |    0.9538 |
| esm150m_neighbour_20x_filtered   | all          |       0.8081 |    0.0000 |  0.7979 |  0.8191 |         0.0055 |          299 |    0.6692 |
| esm150m_neighbour_20x_filtered   | ultra_sparse |       0.7303 |    0.0000 |  0.7037 |  0.7530 |         0.0094 |           96 |    0.7950 |
| esm150m_neighbour_20x_filtered   | sparse       |       0.8390 |    0.0000 |  0.8259 |  0.8516 |         0.0026 |          203 |    0.9847 |
| esm150m_threshold_20x_unfiltered | all          |       0.7643 |    0.0000 |  0.7475 |  0.7795 |         0.0612 |          409 |    0.0001 |
| esm150m_threshold_20x_unfiltered | ultra_sparse |       0.7034 |    0.0000 |  0.6749 |  0.7277 |         0.0790 |          147 |    0.0050 |
| esm150m_threshold_20x_unfiltered | sparse       |       0.7912 |    0.0000 |  0.7728 |  0.8102 |         0.0482 |          262 |    0.0080 |
| esm150m_threshold_20x_filtered   | all          |       0.7626 |    0.0000 |  0.7481 |  0.7770 |         0.0530 |          394 |    0.0005 |
| esm150m_threshold_20x_filtered   | ultra_sparse |       0.7022 |    0.0000 |  0.6751 |  0.7265 |         0.0578 |          130 |    0.0224 |
| esm150m_threshold_20x_filtered   | sparse       |       0.7886 |    0.0000 |  0.7678 |  0.8074 |         0.0495 |          264 |    0.0063 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_neighbour_1x_unfiltered` / `all`: mean per-protein change -0.0108 over 257 proteins, p = 0.409 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0165 over 88 proteins, p = 0.382 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_1x_unfiltered` / `sparse`: mean per-protein change -0.0066 over 169 proteins, p = 0.625 --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `all`: mean per-protein change +0.0138 over 288 proteins, p = 0.253 --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0012 over 107 proteins, p = 0.994 --- **NOT distinguishable from noise**.
- `esm150m_threshold_1x_unfiltered` / `sparse`: mean per-protein change +0.0248 over 181 proteins, p = 0.039 --- **distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `all`: mean per-protein change -0.0020 over 300 proteins, p = 0.877 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0142 over 100 proteins, p = 0.422 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `sparse`: mean per-protein change +0.0070 over 200 proteins, p = 0.646 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `all`: mean per-protein change -0.0037 over 276 proteins, p = 0.742 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0153 over 89 proteins, p = 0.387 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `sparse`: mean per-protein change +0.0048 over 187 proteins, p = 0.856 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0388 over 363 proteins, p = 0.00876 --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0448 over 125 proteins, p = 0.074 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 over 238 proteins, p = 0.0459 --- **distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `all`: mean per-protein change +0.0225 over 343 proteins, p = 0.114 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change +0.0094 over 110 proteins, p = 0.689 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0321 over 233 proteins, p = 0.0688 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `all`: mean per-protein change +0.0073 over 303 proteins, p = 0.544 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0142 over 98 proteins, p = 0.639 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_unfiltered` / `sparse`: mean per-protein change +0.0022 over 205 proteins, p = 0.954 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `all`: mean per-protein change +0.0055 over 299 proteins, p = 0.669 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0094 over 96 proteins, p = 0.795 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_20x_filtered` / `sparse`: mean per-protein change +0.0026 over 203 proteins, p = 0.985 --- **NOT distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0612 over 409 proteins, p = 0.000122 --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0790 over 147 proteins, p = 0.00496 --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0482 over 262 proteins, p = 0.00803 --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `all`: mean per-protein change +0.0530 over 394 proteins, p = 0.000538 --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0578 over 130 proteins, p = 0.0224 --- **distinguishable from noise**.
- `esm150m_threshold_20x_filtered` / `sparse`: mean per-protein change +0.0495 over 264 proteins, p = 0.00633 --- **distinguishable from noise**.

