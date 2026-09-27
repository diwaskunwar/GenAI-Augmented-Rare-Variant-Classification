# Does the gain from pooling track label scarcity? (ESM2-150M)

1,003 genes with a defined per-gene AUROC and a known training-set size, spanning 2 to 20 training variants.

Spearman correlation between a gene's training-set size and its gain from pooling: **-0.018** (p = 0.58).

| n_train      |   genes |   median_train_variants |   mean_gain |   median_gain |
|:-------------|--------:|------------------------:|------------:|--------------:|
| (1.999, 4.0] |     256 |                       3 |      0.1914 |             0 |
| (11.0, 20.0] |     233 |                      15 |      0.1464 |             0 |
| (4.0, 7.0]   |     280 |                       6 |      0.1964 |             0 |
| (7.0, 11.0]  |     234 |                       9 |      0.151  |             0 |

The median gain is +0.0000 in every quartile: most genes are unchanged by the switch (566 of 1,003), and the mean reflects that when a gene does move, it usually moves up.

## Reading

The gain is flat across gene size. Pooling is not simply compensating for a shortage of labels in the smallest genes: over the whole range this benchmark spans, the per-gene estimator is the wrong estimator rather than an under-supplied one. That is the stronger reading, and the less comfortable, because it means adding labels to a gene -- by augmentation or by any other means -- does not address what is actually limiting accuracy.

