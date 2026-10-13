# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                                   | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:--------------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                              | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |            0 |  nan      |
| baseline                              | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |            0 |  nan      |
| baseline                              | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |            0 |  nan      |
| esm150m_threshold_5x_unfiltered       | all          |       0.7713 |    0.0000 |  0.7579 |  0.7871 |         0.0398 |          360 |    0.0065 |
| esm150m_threshold_5x_unfiltered       | ultra_sparse |       0.7094 |    0.0000 |  0.6859 |  0.7316 |         0.0472 |          122 |    0.0633 |
| esm150m_threshold_5x_unfiltered       | sparse       |       0.7982 |    0.0000 |  0.7798 |  0.8174 |         0.0344 |          238 |    0.0386 |
| esm150m_threshold_5x_seed1_unfiltered | all          |       0.7702 |    0.0000 |  0.7540 |  0.7830 |         0.0402 |          360 |    0.0076 |
| esm150m_threshold_5x_seed1_unfiltered | ultra_sparse |       0.6999 |    0.0000 |  0.6737 |  0.7247 |         0.0389 |          128 |    0.1724 |
| esm150m_threshold_5x_seed1_unfiltered | sparse       |       0.8008 |    0.0000 |  0.7828 |  0.8183 |         0.0412 |          232 |    0.0085 |
| esm150m_threshold_5x_seed2_unfiltered | all          |       0.7676 |    0.0000 |  0.7535 |  0.7835 |         0.0386 |          363 |    0.0096 |
| esm150m_threshold_5x_seed2_unfiltered | ultra_sparse |       0.7004 |    0.0000 |  0.6757 |  0.7254 |         0.0354 |          119 |    0.1619 |
| esm150m_threshold_5x_seed2_unfiltered | sparse       |       0.7966 |    0.0000 |  0.7771 |  0.8147 |         0.0410 |          244 |    0.0123 |
| esm150m_threshold_5x_seed3_unfiltered | all          |       0.7694 |    0.0000 |  0.7555 |  0.7842 |         0.0387 |          355 |    0.0040 |
| esm150m_threshold_5x_seed3_unfiltered | ultra_sparse |       0.7048 |    0.0000 |  0.6812 |  0.7309 |         0.0436 |          115 |    0.0853 |
| esm150m_threshold_5x_seed3_unfiltered | sparse       |       0.7973 |    0.0000 |  0.7791 |  0.8168 |         0.0351 |          240 |    0.0120 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0398 over 360 proteins, p = 0.00649 --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0472 over 122 proteins, p = 0.0633 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 over 238 proteins, p = 0.0386 --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed1_unfiltered` / `all`: mean per-protein change +0.0402 over 360 proteins, p = 0.0076 --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed1_unfiltered` / `ultra_sparse`: mean per-protein change +0.0389 over 128 proteins, p = 0.172 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_seed1_unfiltered` / `sparse`: mean per-protein change +0.0412 over 232 proteins, p = 0.00846 --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed2_unfiltered` / `all`: mean per-protein change +0.0386 over 363 proteins, p = 0.00964 --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed2_unfiltered` / `ultra_sparse`: mean per-protein change +0.0354 over 119 proteins, p = 0.162 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_seed2_unfiltered` / `sparse`: mean per-protein change +0.0410 over 244 proteins, p = 0.0123 --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed3_unfiltered` / `all`: mean per-protein change +0.0387 over 355 proteins, p = 0.00399 --- **distinguishable from noise**.
- `esm150m_threshold_5x_seed3_unfiltered` / `ultra_sparse`: mean per-protein change +0.0436 over 115 proteins, p = 0.0853 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_seed3_unfiltered` / `sparse`: mean per-protein change +0.0351 over 240 proteins, p = 0.012 --- **distinguishable from noise**.

