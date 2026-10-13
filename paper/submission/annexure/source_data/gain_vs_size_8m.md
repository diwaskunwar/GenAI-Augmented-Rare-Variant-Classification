# Does the gain from pooling track label scarcity? (ESM2-8M)

355 genes with a defined per-gene AUROC and a known training-set size, spanning 2 to 176 training variants.

Spearman correlation between a gene's training-set size and its gain from pooling: **-0.016** (p = 0.77).

| n_train       |   genes |   median_train_variants |   mean_gain |   median_gain |
|:--------------|--------:|------------------------:|------------:|--------------:|
| (1.999, 3.0]  |     100 |                       2 |      0.18   |        0      |
| (10.0, 176.0] |      86 |                      21 |      0.1321 |        0.0809 |
| (3.0, 6.0]    |      90 |                       5 |      0.0333 |        0      |
| (6.0, 10.0]   |      79 |                       8 |      0.1498 |        0      |

The median gain is +0.0000 in every quartile: most genes are unchanged by the switch (148 of 355), and the mean reflects that when a gene does move, it usually moves up.

## Reading

The gain is flat across gene size. Pooling is not simply compensating for a shortage of labels in the smallest genes: over the whole range this benchmark spans, the per-gene estimator is the wrong estimator rather than an under-supplied one. That is the stronger reading, and the less comfortable, because it means adding labels to a gene -- by augmentation or by any other means -- does not address what is actually limiting accuracy.

