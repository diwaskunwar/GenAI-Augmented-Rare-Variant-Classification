# Does the per-gene result depend on the classifier? (ESM2-150M)

1,512 genes, 3,842 test variants. Every column is macro-averaged AUROC within genes, so the families differ only in how the classifier is fitted.

The untrained zero-shot score reaches **0.8256** on the same genes and is the line every trained estimator has to clear.

| family        |   per_gene |   pooled |   pooled_minus_per_gene |   p_value |   genes_better |   genes_tied |   genes_worse |   pooled_minus_zero_shot |   p_vs_zero_shot |   seconds |
|:--------------|-----------:|---------:|------------------------:|----------:|---------------:|-------------:|--------------:|-------------------------:|-----------------:|----------:|
| logreg        |     0.6876 |   0.8615 |                  0.1739 |    0.0000 |            334 |          564 |           105 |                   0.0359 |           0.0001 |   11.5000 |
| hist_gb       |     0.5731 |   0.8688 |                  0.2957 |    0.0000 |            623 |          278 |           102 |                   0.0432 |           0.0000 |  281.1000 |
| random_forest |     0.6655 |   0.8598 |                  0.1944 |    0.0000 |            419 |          470 |           114 |                   0.0343 |           0.0002 |  353.9000 |
| mlp           |     0.6842 |   0.8712 |                  0.1870 |    0.0000 |            348 |          559 |            96 |                   0.0457 |           0.0000 |  159.3000 |

## Reading this

`pooled_minus_per_gene` is the mean paired difference over genes, with a Wilcoxon signed-rank test. A positive value means fitting one classifier across all genes beats fitting one per gene, measured gene by gene.

**Every family points the same way.** The per-gene estimator loses to the pooled one under a linear model, two tree ensembles and a neural network. The result is therefore a property of the regime -- roughly a dozen labels in a space of hundreds of dimensions -- and not of logistic regression.

4 of 4 families beat the untrained score when pooled. That is the weaker and more important comparison: a trained model that cannot clear the zero-shot line is not earning its labels.
