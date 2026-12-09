# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                              | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:---------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                         | all          |       0.7924 |    0.0000 |  0.7797 |  0.8047 |       nan      |            0 |  nan      |
| baseline                         | ultra_sparse |       0.6913 |    0.0000 |  0.6671 |  0.7164 |       nan      |            0 |  nan      |
| baseline                         | sparse       |       0.8424 |    0.0000 |  0.8330 |  0.8550 |       nan      |            0 |  nan      |
| esm650m_neighbour_5x_unfiltered  | all          |       0.8174 |    0.0000 |  0.8044 |  0.8275 |         0.0328 |          304 |    0.0083 |
| esm650m_neighbour_5x_unfiltered  | ultra_sparse |       0.7368 |    0.0000 |  0.7138 |  0.7558 |         0.0307 |          101 |    0.2250 |
| esm650m_neighbour_5x_unfiltered  | sparse       |       0.8491 |    0.0000 |  0.8355 |  0.8623 |         0.0344 |          203 |    0.0146 |
| esm650m_neighbour_5x_filtered    | all          |       0.8127 |    0.0000 |  0.8008 |  0.8226 |         0.0271 |          287 |    0.0208 |
| esm650m_neighbour_5x_filtered    | ultra_sparse |       0.7276 |    0.0000 |  0.7018 |  0.7472 |         0.0153 |           89 |    0.6147 |
| esm650m_neighbour_5x_filtered    | sparse       |       0.8481 |    0.0000 |  0.8372 |  0.8607 |         0.0357 |          198 |    0.0064 |
| esm650m_neighbour_20x_unfiltered | all          |       0.8191 |    0.0000 |  0.8089 |  0.8302 |         0.0264 |          309 |    0.0344 |
| esm650m_neighbour_20x_unfiltered | ultra_sparse |       0.7429 |    0.0000 |  0.7240 |  0.7608 |         0.0153 |          115 |    0.6611 |
| esm650m_neighbour_20x_unfiltered | sparse       |       0.8492 |    0.0000 |  0.8373 |  0.8626 |         0.0346 |          194 |    0.0078 |
| esm650m_neighbour_20x_filtered   | all          |       0.8182 |    0.0000 |  0.8061 |  0.8309 |         0.0206 |          320 |    0.0995 |
| esm650m_neighbour_20x_filtered   | ultra_sparse |       0.7425 |    0.0000 |  0.7173 |  0.7663 |         0.0118 |          111 |    0.7313 |
| esm650m_neighbour_20x_filtered   | sparse       |       0.8486 |    0.0000 |  0.8360 |  0.8629 |         0.0270 |          209 |    0.0363 |
| esm650m_threshold_5x_unfiltered  | all          |       0.7648 |    0.0000 |  0.7505 |  0.7796 |         0.0213 |          349 |    0.1372 |
| esm650m_threshold_5x_unfiltered  | ultra_sparse |       0.6940 |    0.0000 |  0.6680 |  0.7174 |         0.0283 |          120 |    0.3983 |
| esm650m_threshold_5x_unfiltered  | sparse       |       0.7960 |    0.0000 |  0.7790 |  0.8138 |         0.0162 |          229 |    0.2684 |
| esm650m_threshold_5x_filtered    | all          |       0.7610 |    0.0000 |  0.7481 |  0.7760 |        -0.0022 |          349 |    0.8393 |
| esm650m_threshold_5x_filtered    | ultra_sparse |       0.6849 |    0.0000 |  0.6591 |  0.7083 |        -0.0059 |          113 |    0.7134 |
| esm650m_threshold_5x_filtered    | sparse       |       0.7963 |    0.0000 |  0.7741 |  0.8166 |         0.0005 |          236 |    0.9286 |
| esm650m_threshold_20x_unfiltered | all          |       0.7500 |    0.0000 |  0.7356 |  0.7672 |         0.0242 |          414 |    0.1349 |
| esm650m_threshold_20x_unfiltered | ultra_sparse |       0.6766 |    0.0000 |  0.6486 |  0.7011 |         0.0047 |          155 |    0.9211 |
| esm650m_threshold_20x_unfiltered | sparse       |       0.7855 |    0.0000 |  0.7665 |  0.8060 |         0.0384 |          259 |    0.0187 |
| esm650m_threshold_20x_filtered   | all          |       0.7469 |    0.0000 |  0.7310 |  0.7620 |         0.0126 |          410 |    0.4442 |
| esm650m_threshold_20x_filtered   | ultra_sparse |       0.6725 |    0.0000 |  0.6443 |  0.6969 |        -0.0106 |          152 |    0.6783 |
| esm650m_threshold_20x_filtered   | sparse       |       0.7816 |    0.0000 |  0.7609 |  0.8019 |         0.0296 |          258 |    0.0589 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm650m_neighbour_5x_unfiltered` / `all`: mean per-protein change +0.0328 over 304 proteins, p = 0.00829 --- **distinguishable from noise**.
- `esm650m_neighbour_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0307 over 101 proteins, p = 0.225 --- **NOT distinguishable from noise**.
- `esm650m_neighbour_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 over 203 proteins, p = 0.0146 --- **distinguishable from noise**.
- `esm650m_neighbour_5x_filtered` / `all`: mean per-protein change +0.0271 over 287 proteins, p = 0.0208 --- **distinguishable from noise**.
- `esm650m_neighbour_5x_filtered` / `ultra_sparse`: mean per-protein change +0.0153 over 89 proteins, p = 0.615 --- **NOT distinguishable from noise**.
- `esm650m_neighbour_5x_filtered` / `sparse`: mean per-protein change +0.0357 over 198 proteins, p = 0.0064 --- **distinguishable from noise**.
- `esm650m_neighbour_20x_unfiltered` / `all`: mean per-protein change +0.0264 over 309 proteins, p = 0.0344 --- **distinguishable from noise**.
- `esm650m_neighbour_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0153 over 115 proteins, p = 0.661 --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_unfiltered` / `sparse`: mean per-protein change +0.0346 over 194 proteins, p = 0.00779 --- **distinguishable from noise**.
- `esm650m_neighbour_20x_filtered` / `all`: mean per-protein change +0.0206 over 320 proteins, p = 0.0995 --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0118 over 111 proteins, p = 0.731 --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_filtered` / `sparse`: mean per-protein change +0.0270 over 209 proteins, p = 0.0363 --- **distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0213 over 349 proteins, p = 0.137 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0283 over 120 proteins, p = 0.398 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0162 over 229 proteins, p = 0.268 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `all`: mean per-protein change -0.0022 over 349 proteins, p = 0.839 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0059 over 113 proteins, p = 0.713 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0005 over 236 proteins, p = 0.929 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0242 over 414 proteins, p = 0.135 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0047 over 155 proteins, p = 0.921 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0384 over 259 proteins, p = 0.0187 --- **distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `all`: mean per-protein change +0.0126 over 410 proteins, p = 0.444 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `ultra_sparse`: mean per-protein change -0.0106 over 152 proteins, p = 0.678 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `sparse`: mean per-protein change +0.0296 over 258 proteins, p = 0.0589 --- **NOT distinguishable from noise**.

