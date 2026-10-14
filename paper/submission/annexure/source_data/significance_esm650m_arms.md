# Effect sizes with uncertainty

3 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                              | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:---------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                         | all          |       0.7924 |    0.0000 |  0.7798 |  0.8047 |       nan      |            0 |  nan      |
| baseline                         | ultra_sparse |       0.6914 |    0.0000 |  0.6672 |  0.7165 |       nan      |            0 |  nan      |
| baseline                         | sparse       |       0.8424 |    0.0000 |  0.8330 |  0.8550 |       nan      |            0 |  nan      |
| esm650m_threshold_20x_unfiltered | all          |       0.7500 |    0.0000 |  0.7346 |  0.7657 |         0.0227 |          412 |    0.1689 |
| esm650m_threshold_20x_unfiltered | ultra_sparse |       0.6766 |    0.0000 |  0.6507 |  0.7011 |         0.0012 |          152 |    0.9375 |
| esm650m_threshold_20x_unfiltered | sparse       |       0.7855 |    0.0000 |  0.7669 |  0.8057 |         0.0384 |          260 |    0.0212 |
| esm650m_threshold_20x_filtered   | all          |       0.7469 |    0.0000 |  0.7277 |  0.7622 |         0.0111 |          408 |    0.5169 |
| esm650m_threshold_20x_filtered   | ultra_sparse |       0.6725 |    0.0000 |  0.6438 |  0.6967 |        -0.0142 |          149 |    0.6704 |
| esm650m_threshold_20x_filtered   | sparse       |       0.7816 |    0.0000 |  0.7623 |  0.8005 |         0.0296 |          259 |    0.0649 |
| esm650m_threshold_5x_unfiltered  | all          |       0.7648 |    0.0000 |  0.7521 |  0.7802 |         0.0198 |          345 |    0.1724 |
| esm650m_threshold_5x_unfiltered  | ultra_sparse |       0.6940 |    0.0000 |  0.6714 |  0.7153 |         0.0248 |          116 |    0.3786 |
| esm650m_threshold_5x_unfiltered  | sparse       |       0.7960 |    0.0000 |  0.7784 |  0.8152 |         0.0162 |          229 |    0.2824 |
| esm650m_threshold_5x_filtered    | all          |       0.7610 |    0.0000 |  0.7455 |  0.7766 |        -0.0037 |          345 |    0.7502 |
| esm650m_threshold_5x_filtered    | ultra_sparse |       0.6849 |    0.0000 |  0.6566 |  0.7130 |        -0.0094 |          109 |    0.7585 |
| esm650m_threshold_5x_filtered    | sparse       |       0.7963 |    0.0000 |  0.7779 |  0.8138 |         0.0005 |          236 |    0.9450 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm650m_threshold_20x_unfiltered` / `all`: mean per-protein change +0.0227 over 412 proteins, p = 0.169 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0012 over 152 proteins, p = 0.937 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_unfiltered` / `sparse`: mean per-protein change +0.0384 over 260 proteins, p = 0.0212 --- **distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `all`: mean per-protein change +0.0111 over 408 proteins, p = 0.517 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `ultra_sparse`: mean per-protein change -0.0142 over 149 proteins, p = 0.67 --- **NOT distinguishable from noise**.
- `esm650m_threshold_20x_filtered` / `sparse`: mean per-protein change +0.0296 over 259 proteins, p = 0.0649 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0198 over 345 proteins, p = 0.172 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0248 over 116 proteins, p = 0.379 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0162 over 229 proteins, p = 0.282 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `all`: mean per-protein change -0.0037 over 345 proteins, p = 0.75 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0094 over 109 proteins, p = 0.758 --- **NOT distinguishable from noise**.
- `esm650m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0005 over 236 proteins, p = 0.945 --- **NOT distinguishable from noise**.

