# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                                   | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_evaluable |   n_changed |   p_value |   p_pratt |
|:--------------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|--------------:|------------:|----------:|----------:|
| baseline                              | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                              | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                              | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |             0 |           0 |  nan      |  nan      |
| esm150m_threshold_5x_unfiltered       | all          |       0.7713 |    0.0000 |  0.7579 |  0.7871 |         0.0398 |          1003 |         364 |    0.0070 |    0.0042 |
| esm150m_threshold_5x_unfiltered       | ultra_sparse |       0.7094 |    0.0000 |  0.6859 |  0.7316 |         0.0472 |           424 |         126 |    0.0590 |    0.0698 |
| esm150m_threshold_5x_unfiltered       | sparse       |       0.7982 |    0.0000 |  0.7798 |  0.8174 |         0.0344 |           579 |         238 |    0.0459 |    0.0276 |
| esm150m_threshold_5x_seed1_unfiltered | all          |       0.7702 |    0.0000 |  0.7540 |  0.7830 |         0.0402 |          1003 |         363 |    0.0075 |    0.0022 |
| esm150m_threshold_5x_seed1_unfiltered | ultra_sparse |       0.6999 |    0.0000 |  0.6737 |  0.7247 |         0.0389 |           424 |         131 |    0.1386 |    0.1352 |
| esm150m_threshold_5x_seed1_unfiltered | sparse       |       0.8008 |    0.0000 |  0.7828 |  0.8183 |         0.0412 |           579 |         232 |    0.0097 |    0.0054 |
| esm150m_threshold_5x_seed2_unfiltered | all          |       0.7676 |    0.0000 |  0.7535 |  0.7835 |         0.0386 |          1003 |         365 |    0.0100 |    0.0014 |
| esm150m_threshold_5x_seed2_unfiltered | ultra_sparse |       0.7004 |    0.0000 |  0.6757 |  0.7254 |         0.0354 |           424 |         121 |    0.1510 |    0.1662 |
| esm150m_threshold_5x_seed2_unfiltered | sparse       |       0.7966 |    0.0000 |  0.7771 |  0.8147 |         0.0410 |           579 |         244 |    0.0147 |    0.0030 |
| esm150m_threshold_5x_seed3_unfiltered | all          |       0.7694 |    0.0000 |  0.7555 |  0.7842 |         0.0387 |          1003 |         355 |    0.0037 |    0.0062 |
| esm150m_threshold_5x_seed3_unfiltered | ultra_sparse |       0.7048 |    0.0000 |  0.6812 |  0.7309 |         0.0436 |           424 |         116 |    0.0881 |    0.0653 |
| esm150m_threshold_5x_seed3_unfiltered | sparse       |       0.7973 |    0.0000 |  0.7791 |  0.8168 |         0.0351 |           579 |         239 |    0.0139 |    0.0357 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged ones included. `n_changed` counts the proteins whose AUROC moved: the signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with the unchanged proteins kept in the ranking.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0398 averaged over 1003 evaluable proteins, 364 of which changed; p = 0.00702 (Pratt 0.0042) --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0472 averaged over 424 evaluable proteins, 126 of which changed; p = 0.059 (Pratt 0.0698) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 averaged over 579 evaluable proteins, 238 of which changed; p = 0.0459 (Pratt 0.0276) --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed1_unfiltered` / `all`: mean per-protein change +0.0402 averaged over 1003 evaluable proteins, 363 of which changed; p = 0.00749 (Pratt 0.00219) --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed1_unfiltered` / `ultra_sparse`: mean per-protein change +0.0389 averaged over 424 evaluable proteins, 131 of which changed; p = 0.139 (Pratt 0.135) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_seed1_unfiltered` / `sparse`: mean per-protein change +0.0412 averaged over 579 evaluable proteins, 232 of which changed; p = 0.00971 (Pratt 0.00539) --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed2_unfiltered` / `all`: mean per-protein change +0.0386 averaged over 1003 evaluable proteins, 365 of which changed; p = 0.01 (Pratt 0.00141) --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed2_unfiltered` / `ultra_sparse`: mean per-protein change +0.0354 averaged over 424 evaluable proteins, 121 of which changed; p = 0.151 (Pratt 0.166) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_seed2_unfiltered` / `sparse`: mean per-protein change +0.0410 averaged over 579 evaluable proteins, 244 of which changed; p = 0.0147 (Pratt 0.00301) --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed3_unfiltered` / `all`: mean per-protein change +0.0387 averaged over 1003 evaluable proteins, 355 of which changed; p = 0.00371 (Pratt 0.00624) --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed3_unfiltered` / `ultra_sparse`: mean per-protein change +0.0436 averaged over 424 evaluable proteins, 116 of which changed; p = 0.0881 (Pratt 0.0653) --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_seed3_unfiltered` / `sparse`: mean per-protein change +0.0351 averaged over 579 evaluable proteins, 239 of which changed; p = 0.0139 (Pratt 0.0357) --- **distinguishable from noise**.

