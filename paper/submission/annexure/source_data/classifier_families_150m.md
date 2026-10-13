# Does the per-gene result depend on the classifier? (ESM2-150M)

1,512 genes, 3,842 test variants. Every column is macro-averaged AUROC within genes, so the families differ only in how the classifier is fitted.

The untrained zero-shot score reaches **0.8256** on the same genes and is the line every trained estimator has to clear.

| family        |   per_gene |   pooled |   pooled_minus_per_gene |   p_value |   genes_better |   genes_tied |   genes_worse |   pooled_minus_zero_shot |   p_vs_zero_shot |   seconds |
|:--------------|-----------:|---------:|------------------------:|----------:|---------------:|-------------:|--------------:|-------------------------:|-----------------:|----------:|
| logreg        |     0.6876 |   0.8615 |                  0.1739 |    0.0000 |            331 |          568 |           104 |                   0.0359 |           0.0001 |   27.3000 |
| hist_gb       |     0.5731 |   0.8675 |                  0.2945 |    0.0000 |            622 |          276 |           105 |                   0.0420 |           0.0000 |  640.5000 |
| random_forest |     0.6534 |   0.8552 |                  0.2019 |    0.0000 |            445 |          436 |           122 |                   0.0297 |           0.0012 |  790.5000 |
| mlp           |     0.6847 |   0.8768 |                  0.1921 |    0.0000 |            347 |          561 |            95 |                   0.0512 |           0.0000 |  457.8000 |

## Reading this

`pooled_minus_per_gene` is the mean paired difference over genes, with a Wilcoxon signed-rank test. A positive value means fitting one classifier across all genes beats fitting one per gene, measured gene by gene.

**Every family points the same way.** The per-gene estimator loses to the pooled one under a linear model, two tree ensembles and a neural network. The result is therefore a property of the regime -- roughly a dozen labels in a space of hundreds of dimensions -- and not of logistic regression.

4 of 4 families beat the untrained score when pooled. That is the weaker and more important comparison: a trained model that cannot clear the zero-shot line is not earning its labels.
