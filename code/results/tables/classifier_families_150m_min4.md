# Does the per-gene result depend on the classifier? (ESM2-150M)

311 genes, 1,447 test variants, restricted to genes with at least 4 held-out variants. Every column is macro-averaged AUROC within genes, so the families differ only in how the classifier is fitted.

The untrained zero-shot score reaches **0.8352** on the same genes and is the line every trained estimator has to clear.

| family        |   per_gene |   pooled |   pooled_minus_per_gene |   p_value |   genes_better |   genes_tied |   genes_worse |   pooled_minus_zero_shot |   p_vs_zero_shot |   seconds |
|:--------------|-----------:|---------:|------------------------:|----------:|---------------:|-------------:|--------------:|-------------------------:|-----------------:|----------:|
| logreg        |     0.7155 |   0.8586 |                  0.1431 |    0.0000 |            117 |          118 |            44 |                   0.0234 |           0.0607 |    2.7000 |
| hist_gb       |     0.5897 |   0.8616 |                  0.2719 |    0.0000 |            192 |           56 |            31 |                   0.0264 |           0.0111 |   64.8000 |
| random_forest |     0.7239 |   0.8563 |                  0.1325 |    0.0000 |            105 |          133 |            41 |                   0.0211 |           0.0658 |   79.7000 |
| mlp           |     0.6962 |   0.8829 |                  0.1867 |    0.0000 |            126 |          118 |            35 |                   0.0477 |           0.0010 |   27.0000 |

## Reading this

`pooled_minus_per_gene` is the mean paired difference over genes, with a Wilcoxon signed-rank test. A positive value means fitting one classifier across all genes beats fitting one per gene, measured gene by gene.

**Every family points the same way.** The per-gene estimator loses to the pooled one under a linear model, two tree ensembles and a neural network. The result is therefore a property of the regime -- roughly a dozen labels in a space of hundreds of dimensions -- and not of logistic regression.

4 of 4 families beat the untrained score when pooled. That is the weaker and more important comparison: a trained model that cannot clear the zero-shot line is not earning its labels.
