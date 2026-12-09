# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                              | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_evaluable |   n_changed |   p_value |   p_pratt |
|:---------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|--------------:|------------:|----------:|----------:|
| baseline                         | all          |       0.7924 |    0.0000 |  0.7797 |  0.8047 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                         | ultra_sparse |       0.6913 |    0.0000 |  0.6672 |  0.7164 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                         | sparse       |       0.8424 |    0.0000 |  0.8330 |  0.8550 |       nan      |             0 |           0 |  nan      |  nan      |
| esm650m_neighbour_5x_unfiltered  | all          |       0.8174 |    0.0000 |  0.8044 |  0.8275 |         0.0343 |          1003 |         305 |    0.0056 |    0.0076 |
| esm650m_neighbour_5x_unfiltered  | ultra_sparse |       0.7368 |    0.0000 |  0.7138 |  0.7558 |         0.0342 |           424 |         102 |    0.1513 |    0.1156 |
| esm650m_neighbour_5x_unfiltered  | sparse       |       0.8491 |    0.0000 |  0.8355 |  0.8623 |         0.0344 |           579 |         203 |    0.0146 |    0.0291 |
| esm650m_neighbour_5x_filtered    | all          |       0.8127 |    0.0000 |  0.8008 |  0.8226 |         0.0286 |          1003 |         289 |    0.0146 |    0.0104 |
| esm650m_neighbour_5x_filtered    | ultra_sparse |       0.7276 |    0.0000 |  0.7018 |  0.7472 |         0.0189 |           424 |          91 |    0.5182 |    0.2735 |
| esm650m_neighbour_5x_filtered    | sparse       |       0.8481 |    0.0000 |  0.8372 |  0.8607 |         0.0357 |           579 |         198 |    0.0064 |    0.0149 |
| esm650m_threshold_5x_unfiltered  | all          |       0.7648 |    0.0000 |  0.7521 |  0.7802 |         0.0228 |          1003 |         351 |    0.1104 |    0.0442 |
| esm650m_threshold_5x_unfiltered  | ultra_sparse |       0.6940 |    0.0000 |  0.6714 |  0.7153 |         0.0318 |           424 |         122 |    0.3320 |    0.1275 |
| esm650m_threshold_5x_unfiltered  | sparse       |       0.7960 |    0.0000 |  0.7784 |  0.8152 |         0.0162 |           579 |         229 |    0.2684 |    0.1784 |
| esm650m_threshold_5x_filtered    | all          |       0.7610 |    0.0000 |  0.7455 |  0.7766 |        -0.0007 |          1003 |         351 |    0.9260 |    0.7872 |
| esm650m_threshold_5x_filtered    | ultra_sparse |       0.6849 |    0.0000 |  0.6566 |  0.7129 |        -0.0024 |           424 |         115 |    0.8008 |    0.9709 |
| esm650m_threshold_5x_filtered    | sparse       |       0.7963 |    0.0000 |  0.7779 |  0.8138 |         0.0005 |           579 |         236 |    0.9286 |    0.7540 |
| esm650m_neighbour_20x_unfiltered | all          |       0.8191 |    0.0000 |  0.8076 |  0.8297 |         0.0279 |          1003 |         310 |    0.0246 |    0.0416 |
| esm650m_neighbour_20x_unfiltered | ultra_sparse |       0.7429 |    0.0000 |  0.7232 |  0.7630 |         0.0189 |           424 |         116 |    0.5229 |    0.3755 |
| esm650m_neighbour_20x_unfiltered | sparse       |       0.8492 |    0.0000 |  0.8363 |  0.8617 |         0.0346 |           579 |         194 |    0.0078 |    0.0478 |
| esm650m_neighbour_20x_filtered   | all          |       0.8182 |    0.0000 |  0.8070 |  0.8289 |         0.0221 |          1003 |         321 |    0.0761 |    0.0619 |
| esm650m_neighbour_20x_filtered   | ultra_sparse |       0.7425 |    0.0000 |  0.7234 |  0.7646 |         0.0153 |           424 |         112 |    0.5857 |    0.4671 |
| esm650m_neighbour_20x_filtered   | sparse       |       0.8486 |    0.0000 |  0.8354 |  0.8616 |         0.0270 |           579 |         209 |    0.0363 |    0.0625 |
| esm650m_threshold_20x_unfiltered | all          |       0.7500 |    0.0000 |  0.7356 |  0.7672 |         0.0257 |          1003 |         416 |    0.1105 |    0.0570 |
| esm650m_threshold_20x_unfiltered | ultra_sparse |       0.6766 |    0.0000 |  0.6486 |  0.7011 |         0.0083 |           424 |         157 |    0.8454 |    0.7236 |
| esm650m_threshold_20x_unfiltered | sparse       |       0.7855 |    0.0000 |  0.7665 |  0.8060 |         0.0384 |           579 |         259 |    0.0187 |    0.0217 |
| esm650m_threshold_20x_filtered   | all          |       0.7469 |    0.0000 |  0.7310 |  0.7620 |         0.0141 |          1003 |         412 |    0.3867 |    0.2627 |
| esm650m_threshold_20x_filtered   | ultra_sparse |       0.6725 |    0.0000 |  0.6443 |  0.6969 |        -0.0071 |           424 |         154 |    0.7467 |    0.8417 |
| esm650m_threshold_20x_filtered   | sparse       |       0.7816 |    0.0000 |  0.7609 |  0.8019 |         0.0296 |           579 |         258 |    0.0589 |    0.0796 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged ones included. `n_changed` counts the proteins whose AUROC moved: the signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with the unchanged proteins kept in the ranking.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm650m_neighbour_5x_unfiltered` / `all`: mean per-protein change +0.0343 averaged over 1003 evaluable proteins, 305 of which changed; p = 0.00558 (Pratt 0.0076) --- **distinguishable from noise**.
- `esm650m_neighbour_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0342 averaged over 424 evaluable proteins, 102 of which changed; p = 0.151 (Pratt 0.116) --- **NOT distinguishable from noise**.
- `esm650m_neighbour_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 averaged over 579 evaluable proteins, 203 of which changed; p = 0.0146 (Pratt 0.0291) --- **distinguishable from noise**.
- `esm650m_neighbour_5x_filtered` / `all`: mean per-protein change +0.0286 averaged over 1003 evaluable proteins, 289 of which changed; p = 0.0146 (Pratt 0.0104) --- **distinguishable from noise**.
- `esm650m_neighbour_5x_filtered` / `ultra_sparse`: mean per-protein change +0.0189 averaged over 424 evaluable proteins, 91 of which changed; p = 0.518 (Pratt 0.274) --- **NOT distinguishable from noise**.
- `esm650m_neighbour_5x_filtered` / `sparse`: mean per-protein change +0.0357 averaged over 579 evaluable proteins, 198 of which changed; p = 0.0064 (Pratt 0.0149) --- **distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0228 averaged over 1003 evaluable proteins, 351 of which changed; p = 0.11 (Pratt 0.0442) --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0318 averaged over 424 evaluable proteins, 122 of which changed; p = 0.332 (Pratt 0.127) --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0162 averaged over 579 evaluable proteins, 229 of which changed; p = 0.268 (Pratt 0.178) --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `all`: mean per-protein change -0.0007 averaged over 1003 evaluable proteins, 351 of which changed; p = 0.926 (Pratt 0.787) --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0024 averaged over 424 evaluable proteins, 115 of which changed; p = 0.801 (Pratt 0.971) --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0005 averaged over 579 evaluable proteins, 236 of which changed; p = 0.929 (Pratt 0.754) --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_unfiltered` / `all`: mean per-protein change +0.0279 averaged over 1003 evaluable proteins, 310 of which changed; p = 0.0246 (Pratt 0.0416) --- **distinguishable from noise**.
- `esm650m_neighbour_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0189 averaged over 424 evaluable proteins, 116 of which changed; p = 0.523 (Pratt 0.375) --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_unfiltered` / `sparse`: mean per-protein change +0.0346 averaged over 579 evaluable proteins, 194 of which changed; p = 0.00779 (Pratt 0.0478) --- **distinguishable from noise**.
- `esm650m_neighbour_20x_filtered` / `all`: mean per-protein change +0.0221 averaged over 1003 evaluable proteins, 321 of which changed; p = 0.0761 (Pratt 0.0619) --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_filtered` / `ultra_sparse`: mean per-protein change +0.0153 averaged over 424 evaluable proteins, 112 of which changed; p = 0.586 (Pratt 0.467) --- **NOT distinguishable from noise**.
- `esm650m_neighbour_20x_filtered` / `sparse`: mean per-protein change +0.0270 averaged over 579 evaluable proteins, 209 of which changed; p = 0.0363 (Pratt 0.0625) --- **distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0257 averaged over 1003 evaluable proteins, 416 of which changed; p = 0.111 (Pratt 0.057) --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0083 averaged over 424 evaluable proteins, 157 of which changed; p = 0.845 (Pratt 0.724) --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0384 averaged over 579 evaluable proteins, 259 of which changed; p = 0.0187 (Pratt 0.0217) --- **distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `all`: mean per-protein change +0.0141 averaged over 1003 evaluable proteins, 412 of which changed; p = 0.387 (Pratt 0.263) --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `ultra_sparse`: mean per-protein change -0.0071 averaged over 424 evaluable proteins, 154 of which changed; p = 0.747 (Pratt 0.842) --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `sparse`: mean per-protein change +0.0296 averaged over 579 evaluable proteins, 258 of which changed; p = 0.0589 (Pratt 0.0796) --- **NOT distinguishable from noise**.

