# Effect sizes with uncertainty

1 seeds per arm; 400 bootstrap resamples over *proteins* (not variants, which are clustered within proteins); paired Wilcoxon signed-rank test over per-protein AUROC.

| arm                             | tier         |   auroc_mean |   seed_sd |   ci_lo |   ci_hi |   paired_delta |   n_evaluable |   n_changed |   p_value |   p_pratt |
|:--------------------------------|:-------------|-------------:|----------:|--------:|--------:|---------------:|--------------:|------------:|----------:|----------:|
| baseline                        | all          |       0.7859 |    0.0000 |  0.7733 |  0.7981 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                        | ultra_sparse |       0.6840 |    0.0000 |  0.6534 |  0.7065 |       nan      |             0 |           0 |  nan      |  nan      |
| baseline                        | sparse       |       0.8377 |    0.0000 |  0.8274 |  0.8498 |       nan      |             0 |           0 |  nan      |  nan      |
| esm150m_neighbour_5x_unfiltered | all          |       0.8065 |    0.0000 |  0.7949 |  0.8191 |        -0.0010 |          1003 |         302 |    0.9486 |    0.9353 |
| esm150m_neighbour_5x_unfiltered | ultra_sparse |       0.7277 |    0.0000 |  0.7044 |  0.7516 |        -0.0118 |           424 |         102 |    0.4414 |    0.7775 |
| esm150m_neighbour_5x_unfiltered | sparse       |       0.8384 |    0.0000 |  0.8245 |  0.8510 |         0.0070 |           579 |         200 |    0.6455 |    0.7401 |
| esm150m_neighbour_5x_filtered   | all          |       0.8036 |    0.0000 |  0.7921 |  0.8143 |        -0.0032 |          1003 |         276 |    0.7720 |    0.7226 |
| esm150m_neighbour_5x_filtered   | ultra_sparse |       0.7214 |    0.0000 |  0.6948 |  0.7437 |        -0.0142 |           424 |          89 |    0.4427 |    0.5736 |
| esm150m_neighbour_5x_filtered   | sparse       |       0.8382 |    0.0000 |  0.8256 |  0.8506 |         0.0048 |           579 |         187 |    0.8562 |    0.9851 |
| esm150m_threshold_5x_unfiltered | all          |       0.7713 |    0.0000 |  0.7570 |  0.7880 |         0.0398 |          1003 |         364 |    0.0070 |    0.0042 |
| esm150m_threshold_5x_unfiltered | ultra_sparse |       0.7094 |    0.0000 |  0.6849 |  0.7336 |         0.0472 |           424 |         126 |    0.0590 |    0.0698 |
| esm150m_threshold_5x_unfiltered | sparse       |       0.7982 |    0.0000 |  0.7785 |  0.8168 |         0.0344 |           579 |         238 |    0.0459 |    0.0276 |
| esm150m_threshold_5x_filtered   | all          |       0.7669 |    0.0000 |  0.7526 |  0.7836 |         0.0230 |          1003 |         343 |    0.1053 |    0.1264 |
| esm150m_threshold_5x_filtered   | ultra_sparse |       0.7050 |    0.0000 |  0.6796 |  0.7315 |         0.0106 |           424 |         110 |    0.6225 |    0.6885 |
| esm150m_threshold_5x_filtered   | sparse       |       0.7952 |    0.0000 |  0.7762 |  0.8159 |         0.0321 |           579 |         233 |    0.0688 |    0.1016 |

## How to read this

`seed_sd` is the spread across retraining seeds. If a reported effect is smaller than roughly twice this, it is not distinguishable from the noise of refitting the same model.

`ci_lo`/`ci_hi` bracket pooled AUROC by resampling proteins. Resampling variants instead would give a far narrower and dishonest interval, because variants within a protein share a sequence and a label distribution.

`paired_delta` is the mean change over all `n_evaluable` proteins, unchanged ones included. `n_changed` counts the proteins whose AUROC moved: the signed-rank test `p_value` ranks only those. `p_pratt` repeats the test with the unchanged proteins kept in the ranking.

`p_value` tests the paired per-protein differences. It asks whether the arm helps the typical gene, which is the clinical question. A pooled improvement driven by a handful of variant-rich genes would not show up here, and should not.

## Verdicts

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

