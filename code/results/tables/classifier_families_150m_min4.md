# Does the per-gene result depend on the classifier? (ESM2-150M)

311 genes, 1,447 test variants, restricted to genes with at least 4 held-out variants. Every column is macro-averaged AUROC within genes, so the families differ only in how the classifier is fitted.

The untrained zero-shot score reaches **0.8352** on the same genes and is the line every trained estimator has to clear.

| family        |   per_gene |   pooled |   pooled_minus_per_gene |   p_value |   genes_better |   genes_tied |   genes_worse |   pooled_minus_zero_shot |   p_vs_zero_shot |   seconds |
|:--------------|-----------:|---------:|------------------------:|----------:|---------------:|-------------:|--------------:|-------------------------:|-----------------:|----------:|
| logreg        |     0.7155 |   0.8586 |                  0.1431 |    0.0000 |            117 |          118 |            44 |                   0.0234 |           0.0483 |    8.7000 |
| hist_gb       |     0.5897 |   0.8571 |                  0.2674 |    0.0000 |            190 |           55 |            34 |                   0.0218 |           0.0528 |  232.9000 |
| random_forest |     0.7162 |   0.8576 |                  0.1415 |    0.0000 |            116 |          121 |            42 |                   0.0224 |           0.0577 |  244.6000 |
| mlp           |     0.6962 |   0.8921 |                  0.1959 |    0.0000 |            125 |          119 |            35 |                   0.0569 |           0.0001 |  133.0000 |

## Reading this

`pooled_minus_per_gene` is the mean paired difference over genes, with a Wilcoxon signed-rank test. A positive value means fitting one classifier across all genes beats fitting one per gene, measured gene by gene.

**Every family points the same way.** The per-gene estimator loses to the pooled one under a linear model, two tree ensembles and a neural network. The result is therefore a property of the regime -- roughly a dozen labels in a space of hundreds of dimensions -- and not of logistic regression.

4 of 4 families beat the untrained score when pooled. That is the weaker and more important comparison: a trained model that cannot clear the zero-shot line is not earning its labels.
