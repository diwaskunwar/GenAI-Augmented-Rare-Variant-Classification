# Effect sizes with uncertainty

3 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                             | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_proteins |   p_value |
|:--------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|-------------:|----------:|
| baseline                        | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |            0 |  nan      |
| baseline                        | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |            0 |  nan      |
| baseline                        | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |            0 |  nan      |
| esm150m_neighbour_5x_unfiltered | all          |       0.8065 |    0.0000 |  0.7949 |  0.8191 |        -0.0010 |          300 |    0.9262 |
| esm150m_neighbour_5x_unfiltered | ultra_sparse |       0.7277 |    0.0000 |  0.7044 |  0.7516 |        -0.0118 |           99 |    0.6042 |
| esm150m_neighbour_5x_unfiltered | sparse       |       0.8384 |    0.0000 |  0.8245 |  0.8510 |         0.0070 |          201 |    0.6478 |
| esm150m_neighbour_5x_filtered   | all          |       0.8036 |    0.0000 |  0.7921 |  0.8143 |        -0.0027 |          275 |    0.8031 |
| esm150m_neighbour_5x_filtered   | ultra_sparse |       0.7214 |    0.0000 |  0.6948 |  0.7437 |        -0.0130 |           87 |    0.5122 |
| esm150m_neighbour_5x_filtered   | sparse       |       0.8382 |    0.0000 |  0.8256 |  0.8506 |         0.0048 |          188 |    0.8495 |
| esm150m_threshold_5x_unfiltered | all          |       0.7713 |    0.0000 |  0.7570 |  0.7880 |         0.0398 |          360 |    0.0078 |
| esm150m_threshold_5x_unfiltered | ultra_sparse |       0.7094 |    0.0000 |  0.6849 |  0.7336 |         0.0472 |          122 |    0.0633 |
| esm150m_threshold_5x_unfiltered | sparse       |       0.7982 |    0.0000 |  0.7785 |  0.8168 |         0.0344 |          238 |    0.0503 |
| esm150m_threshold_5x_filtered   | all          |       0.7669 |    0.0000 |  0.7526 |  0.7836 |         0.0235 |          342 |    0.1078 |
| esm150m_threshold_5x_filtered   | ultra_sparse |       0.7050 |    0.0000 |  0.6796 |  0.7315 |         0.0118 |          109 |    0.6256 |
| esm150m_threshold_5x_filtered   | sparse       |       0.7952 |    0.0000 |  0.7762 |  0.8159 |         0.0321 |          233 |    0.0771 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

- `esm150m_neighbour_5x_unfiltered` / `all`: mean per-protein change -0.0010 over 300 proteins, p = 0.926 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `ultra_sparse`: mean per-protein change -0.0118 over 99 proteins, p = 0.604 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_unfiltered` / `sparse`: mean per-protein change +0.0070 over 201 proteins, p = 0.648 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `all`: mean per-protein change -0.0027 over 275 proteins, p = 0.803 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `ultra_sparse`: mean per-protein change -0.0130 over 87 proteins, p = 0.512 --- **NOT distinguishable from noise**.
- `esm150m_neighbour_5x_filtered` / `sparse`: mean per-protein change +0.0048 over 188 proteins, p = 0.849 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `all`: mean per-protein change +0.0398 over 360 proteins, p = 0.00778 --- **distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `ultra_sparse`: mean per-protein change +0.0472 over 122 proteins, p = 0.0633 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_unfiltered` / `sparse`: mean per-protein change +0.0344 over 238 proteins, p = 0.0503 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `all`: mean per-protein change +0.0235 over 342 proteins, p = 0.108 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `ultra_sparse`: mean per-protein change +0.0118 over 109 proteins, p = 0.626 --- **NOT distinguishable from noise**.
- `esm150m_threshold_5x_filtered` / `sparse`: mean per-protein change +0.0321 over 233 proteins, p = 0.0771 --- **NOT distinguishable from noise**.

