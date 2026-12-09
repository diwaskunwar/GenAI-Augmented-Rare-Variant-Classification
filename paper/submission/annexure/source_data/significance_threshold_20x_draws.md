# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                                    | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_evaluable |   n_changed |   p_value |   p_pratt |
|:---------------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|--------------:|------------:|----------:|----------:|
| baseline                               | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                               | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                               | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |             0 |           0 |  nan      |  nan      |
| esm150m_threshold_20x_unfiltered       | all          |       0.7643 |    0.0000 |  0.7497 |  0.7788 |         0.0622 |          1003 |         409 |    0.0001 |    0.0000 |
| esm150m_threshold_20x_unfiltered       | ultra_sparse |       0.7034 |    0.0000 |  0.6791 |  0.7277 |         0.0814 |           424 |         147 |    0.0028 |    0.0034 |
| esm150m_threshold_20x_unfiltered       | sparse       |       0.7912 |    0.0000 |  0.7710 |  0.8129 |         0.0482 |           579 |         262 |    0.0080 |    0.0042 |
| esm150m_threshold_20x_seed1_unfiltered | all          |       0.7652 |    0.0000 |  0.7479 |  0.7784 |         0.0652 |          1003 |         416 |    0.0000 |    0.0000 |
| esm150m_threshold_20x_seed1_unfiltered | ultra_sparse |       0.7056 |    0.0000 |  0.6782 |  0.7311 |         0.0660 |           424 |         143 |    0.0158 |    0.0146 |
| esm150m_threshold_20x_seed1_unfiltered | sparse       |       0.7918 |    0.0000 |  0.7737 |  0.8097 |         0.0646 |           579 |         273 |    0.0005 |    0.0003 |
| esm150m_threshold_20x_seed2_unfiltered | all          |       0.7651 |    0.0000 |  0.7484 |  0.7797 |         0.0561 |          1003 |         413 |    0.0003 |    0.0004 |
| esm150m_threshold_20x_seed2_unfiltered | ultra_sparse |       0.7050 |    0.0000 |  0.6788 |  0.7325 |         0.0590 |           424 |         145 |    0.0290 |    0.0346 |
| esm150m_threshold_20x_seed2_unfiltered | sparse       |       0.7919 |    0.0000 |  0.7715 |  0.8105 |         0.0540 |           579 |         268 |    0.0016 |    0.0034 |
| esm150m_threshold_20x_seed3_unfiltered | all          |       0.7660 |    0.0000 |  0.7510 |  0.7824 |         0.0608 |          1003 |         411 |    0.0001 |    0.0000 |
| esm150m_threshold_20x_seed3_unfiltered | ultra_sparse |       0.7040 |    0.0000 |  0.6795 |  0.7280 |         0.0684 |           424 |         144 |    0.0135 |    0.0120 |
| esm150m_threshold_20x_seed3_unfiltered | sparse       |       0.7935 |    0.0000 |  0.7747 |  0.8145 |         0.0552 |           579 |         267 |    0.0019 |    0.0007 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged ones included. `n_changed` counts the proteins whose AUROC moved: the signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with the unchanged proteins kept in the ranking.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0622 averaged over 1003 evaluable proteins, 409 of which changed; p = 8.66e-05 (Pratt 4.45e-05) --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0814 averaged over 424 evaluable proteins, 147 of which changed; p = 0.0028 (Pratt 0.00336) --- **distinguishable from noise**.
- `esm150m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0482 averaged over 579 evaluable proteins, 262 of which changed; p = 0.00803 (Pratt 0.00422) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed1_unfiltered` / `all`: mean per-protein change +0.0652 averaged over 1003 evaluable proteins, 416 of which changed; p = 3.34e-05 (Pratt 1.2e-05) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed1_unfiltered` / `ultra_sparse`: mean per-protein change +0.0660 averaged over 424 evaluable proteins, 143 of which changed; p = 0.0158 (Pratt 0.0146) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed1_unfiltered` / `sparse`: mean per-protein change +0.0646 averaged over 579 evaluable proteins, 273 of which changed; p = 0.000455 (Pratt 0.000257) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed2_unfiltered` / `all`: mean per-protein change +0.0561 averaged over 1003 evaluable proteins, 413 of which changed; p = 0.000308 (Pratt 0.000395) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed2_unfiltered` / `ultra_sparse`: mean per-protein change +0.0590 averaged over 424 evaluable proteins, 145 of which changed; p = 0.029 (Pratt 0.0346) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed2_unfiltered` / `sparse`: mean per-protein change +0.0540 averaged over 579 evaluable proteins, 268 of which changed; p = 0.00161 (Pratt 0.00342) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed3_unfiltered` / `all`: mean per-protein change +0.0608 averaged over 1003 evaluable proteins, 411 of which changed; p = 0.000132 (Pratt 2.78e-05) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed3_unfiltered` / `ultra_sparse`: mean per-protein change +0.0684 averaged over 424 evaluable proteins, 144 of which changed; p = 0.0135 (Pratt 0.012) --- **distinguishable from noise**.
- `esm150m_threshold_20x_seed3_unfiltered` / `sparse`: mean per-protein change +0.0552 averaged over 579 evaluable proteins, 267 of which changed; p = 0.0019 (Pratt 0.000733) --- **distinguishable from noise**.

