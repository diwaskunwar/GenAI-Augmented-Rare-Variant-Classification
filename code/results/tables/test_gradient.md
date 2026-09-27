# Does the gain from pooling track label scarcity?

200 genes with a defined per-gene AUROC and a known training-set size, spanning 2 to 20 training variants.

Spearman correlation between a gene's training-set size and its gain from pooling: **-0.969** (p = 1.1e-121).

| n_train       |   genes |   median_train_variants |   mean_gain |   median_gain |
|:--------------|--------:|------------------------:|------------:|--------------:|
| (1.999, 7.0]  |      52 |                       4 |      0.3327 |        0.3374 |
| (12.0, 16.25] |      44 |                      15 |      0.1814 |        0.1847 |
| (16.25, 20.0] |      50 |                      19 |      0.1187 |        0.1188 |
| (7.0, 12.0]   |      54 |                      10 |      0.2517 |        0.2548 |

The median gain is +0.2163 in every quartile: most genes are unchanged by the switch (0 of 200), and the mean reflects that when a gene does move, it usually moves up.

## Reading

The gain falls as a gene's training set grows, which is consistent with pooling compensating for a shortage of labels. On that reading the per-gene estimator is under-supplied rather than wrong, and supplying it -- by augmentation or otherwise -- would be expected to help.

