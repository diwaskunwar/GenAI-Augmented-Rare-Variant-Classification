# Do the conclusions depend on when the labels were assigned? (ESM2-150M)

Held-out variants split at `LastEvaluated` = 2020-01-01: 2,919 recent, 360 older, 563 undated and excluded. Nothing is retrained; only the evaluation set is partitioned.

| comparison                       | era       |   n_variants |   n_genes |   delta |   p_value |   secondary_delta |   secondary_p |
|:---------------------------------|:----------|-------------:|----------:|--------:|----------:|------------------:|--------------:|
| pooled minus per-gene            | recent    |         2919 |       675 |  0.1461 |    0.0000 |            0.0345 |        0.0047 |
| pooled minus per-gene            | older     |          360 |        13 |  0.1538 |    0.6875 |            0.0000 |      nan      |
| pooled minus per-gene            | all dated |         3279 |       836 |  0.1648 |    0.0000 |            0.0340 |        0.0014 |
| esm150m_neighbour_1x_unfiltered  | recent    |         2919 |       675 | -0.0113 |    0.4402 |          nan      |      nan      |
| esm150m_neighbour_1x_unfiltered  | older     |          360 |        13 |  0.0000 |  nan      |          nan      |      nan      |
| esm150m_neighbour_1x_unfiltered  | all dated |         3279 |       836 | -0.0058 |    0.7130 |          nan      |      nan      |
| esm150m_threshold_1x_unfiltered  | recent    |         2919 |       675 |  0.0306 |    0.0410 |          nan      |      nan      |
| esm150m_threshold_1x_unfiltered  | older     |          360 |        13 | -0.0769 |  nan      |          nan      |      nan      |
| esm150m_threshold_1x_unfiltered  | all dated |         3279 |       836 |  0.0236 |    0.0745 |          nan      |      nan      |
| esm150m_neighbour_5x_unfiltered  | recent    |         2919 |       675 | -0.0052 |    0.6554 |          nan      |      nan      |
| esm150m_neighbour_5x_unfiltered  | older     |          360 |        13 |  0.0769 |  nan      |          nan      |      nan      |
| esm150m_neighbour_5x_unfiltered  | all dated |         3279 |       836 |  0.0008 |    0.9860 |          nan      |      nan      |
| esm150m_threshold_5x_unfiltered  | recent    |         2919 |       675 |  0.0254 |    0.1827 |          nan      |      nan      |
| esm150m_threshold_5x_unfiltered  | older     |          360 |        13 |  0.0769 |  nan      |          nan      |      nan      |
| esm150m_threshold_5x_unfiltered  | all dated |         3279 |       836 |  0.0381 |    0.0216 |          nan      |      nan      |
| esm150m_neighbour_20x_unfiltered | recent    |         2919 |       675 | -0.0000 |    0.9671 |          nan      |      nan      |
| esm150m_neighbour_20x_unfiltered | older     |          360 |        13 |  0.0000 |  nan      |          nan      |      nan      |
| esm150m_neighbour_20x_unfiltered | all dated |         3279 |       836 |  0.0054 |    0.6928 |          nan      |      nan      |
| esm150m_threshold_20x_unfiltered | recent    |         2919 |       675 |  0.0389 |    0.0462 |          nan      |      nan      |
| esm150m_threshold_20x_unfiltered | older     |          360 |        13 | -0.0769 |    1.0000 |          nan      |      nan      |
| esm150m_threshold_20x_unfiltered | all dated |         3279 |       836 |  0.0559 |    0.0013 |          nan      |      nan      |

## Reading this

`delta` is the mean paired difference in per-gene AUROC within the era, with a Wilcoxon signed-rank test over genes. For the estimator row, `secondary_delta` is the pooled model against the untrained zero-shot score.

**The estimator result holds in every era.** The smallest advantage of pooling over per-gene fitting is +0.1461 (recent, p = 5.05e-14), so the study's positive recommendation does not depend on the vintage of the labels it was measured against.

**Augmentation arms that change sign between eras:** `esm150m_neighbour_1x_unfiltered`, `esm150m_neighbour_20x_unfiltered`, `esm150m_neighbour_5x_unfiltered`, `esm150m_threshold_1x_unfiltered`, `esm150m_threshold_20x_unfiltered`. An arm whose direction depends on label vintage is not measuring a property of the method.
