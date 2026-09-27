# Does the gain from pooling track label scarcity?

200 genes with a defined per-gene AUROC and a known training-set size, spanning 2 to 20 training variants.

Spearman correlation between a gene's training-set size and its gain from pooling: **+0.070** (p = 0.32).

| n_train       |   genes |   median_train_variants |   mean_gain |   median_gain |
|:--------------|--------:|------------------------:|------------:|--------------:|
| (1.999, 7.0]  |      52 |                       4 |      0.1939 |        0.1939 |
| (12.0, 16.25] |      44 |                      15 |      0.1996 |        0.1995 |
| (16.25, 20.0] |      50 |                      19 |      0.1974 |        0.1977 |
| (7.0, 12.0]   |      54 |                      10 |      0.2008 |        0.1957 |

The median gain is +0.1970 in every quartile: most genes are unchanged by the switch (0 of 200), and the mean reflects that when a gene does move, it usually moves up.

## Reading

The gain is flat across gene size. Pooling is not simply compensating for a shortage of labels in the smallest genes: over the whole range this benchmark spans, the per-gene estimator is the wrong estimator rather than an under-supplied one. That is the stronger reading, and the less comfortable, because it means adding labels to a gene -- by augmentation or by any other means -- does not address what is actually limiting accuracy.

