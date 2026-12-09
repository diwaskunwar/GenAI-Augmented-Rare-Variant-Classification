# The recommended estimator against published predictors (ESM2-150M)

3,842 held-out variants. Every AUROC is macro-averaged within genes. Each external predictor is compared on the variants it covers, with the pooled classifier rescored on that same subset (`pooled_on_subset`); `delta_vs_pooled` is predictor minus pooled, paired over genes, Wilcoxon signed-rank. Orientation was fixed on the training split (`flipped`).

`clinical_labels` marks predictors trained on curated pathogenic-variant databases. They may have seen these test variants, so their numbers are an upper bound rather than a fair comparison.

| predictor             | clinical_labels   | flipped   |   variant_coverage |   n_genes |   macro_auroc |   pooled_on_subset |   delta_vs_pooled |   n_changed |   p_vs_pooled |   global_auroc |
|:----------------------|:------------------|:----------|-------------------:|----------:|--------------:|-------------------:|------------------:|------------:|--------------:|---------------:|
| pooled (ESM2-150M)    | False             | False     |             1.0000 |      1003 |        0.8615 |           nan      |          nan      |           0 |      nan      |         0.8893 |
| per-gene (ESM2-150M)  | False             | False     |             1.0000 |      1003 |        0.6876 |           nan      |          nan      |           0 |      nan      |         0.7859 |
| zero-shot (ESM2-150M) | False             | False     |             1.0000 |      1003 |        0.8256 |           nan      |          nan      |           0 |      nan      |         0.8204 |
| AlphaMissense         | False             | False     |             0.8696 |       876 |        0.9494 |             0.8649 |            0.0845 |         171 |        0.0000 |         0.9444 |
| PoET                  | False             | False     |             1.0000 |      1003 |        0.9393 |             0.8615 |            0.0778 |         193 |        0.0000 |         0.9249 |
| TranceptEVE_L         | False             | True      |             1.0000 |      1003 |        0.9317 |             0.8615 |            0.0702 |         204 |        0.0000 |         0.8974 |
| GEMME                 | False             | True      |             1.0000 |      1003 |        0.9267 |             0.8615 |            0.0652 |         215 |        0.0000 |         0.9231 |
| EVE                   | False             | True      |             1.0000 |      1003 |        0.9237 |             0.8615 |            0.0622 |         231 |        0.0000 |         0.9051 |
| CADD                  | False             | False     |             0.9888 |       991 |        0.9191 |             0.8636 |            0.0555 |         247 |        0.0000 |         0.9084 |
| Provean               | False             | False     |             0.8743 |       875 |        0.9008 |             0.8638 |            0.0370 |         204 |        0.0013 |         0.9071 |
| MutationAssessor      | False             | False     |             0.8277 |       810 |        0.9006 |             0.8655 |            0.0352 |         190 |        0.0050 |         0.8822 |
| SIFT                  | False             | False     |             0.8725 |       875 |        0.8975 |             0.8638 |            0.0338 |         240 |        0.0057 |         0.8882 |
| ESM1b                 | False             | True      |             1.0000 |      1003 |        0.8955 |             0.8615 |            0.0340 |         217 |        0.0009 |         0.8989 |
| SIFT4G                | False             | False     |             0.9349 |       935 |        0.8935 |             0.8671 |            0.0264 |         233 |        0.0220 |         0.8819 |
| LIST-S2               | False             | False     |             0.7277 |       721 |        0.8532 |             0.8705 |           -0.0173 |         203 |        0.2374 |         0.8495 |
| PrimateAI             | False             | False     |             0.9643 |       968 |        0.8495 |             0.8625 |           -0.0130 |         277 |        0.3192 |         0.8118 |
| DANN                  | False             | False     |             0.9862 |       988 |        0.8339 |             0.8632 |           -0.0293 |         316 |        0.0269 |         0.8124 |
| LRT                   | False             | False     |             0.9435 |       934 |        0.8074 |             0.8590 |           -0.0516 |         395 |        0.0001 |         0.8163 |
| ClinPred              | True              | False     |             0.9828 |       985 |        0.9879 |             0.8628 |            0.1251 |         206 |        0.0000 |         0.9852 |
| MetaRNN               | True              | False     |             0.9888 |       991 |        0.9833 |             0.8636 |            0.1197 |         206 |        0.0000 |         0.9860 |
| BayesDel (addAF)      | True              | False     |             0.9862 |       988 |        0.9784 |             0.8632 |            0.1153 |         208 |        0.0000 |         0.9758 |
| REVEL                 | True              | False     |             0.8714 |       868 |        0.9487 |             0.8622 |            0.0865 |         177 |        0.0000 |         0.9329 |
| BayesDel (noAF)       | True              | False     |             0.9862 |       988 |        0.9460 |             0.8632 |            0.0829 |         215 |        0.0000 |         0.9364 |
| VEST4                 | True              | False     |             0.9206 |       916 |        0.9444 |             0.8686 |            0.0758 |         201 |        0.0000 |         0.9408 |
| gMVP                  | True              | False     |             0.6939 |       672 |        0.9377 |             0.8727 |            0.0650 |         127 |        0.0000 |         0.9203 |
| VARITY (ER)           | True              | False     |             0.7975 |       784 |        0.9377 |             0.8691 |            0.0686 |         154 |        0.0000 |         0.9342 |
| VARITY (R)            | True              | False     |             0.7975 |       784 |        0.9345 |             0.8691 |            0.0653 |         162 |        0.0000 |         0.9363 |
| PolyPhen2 (HVAR)      | True              | False     |             0.8589 |       847 |        0.9079 |             0.8640 |            0.0439 |         201 |        0.0003 |         0.9074 |
| DEOGEN2               | True              | False     |             0.8277 |       815 |        0.9056 |             0.8645 |            0.0411 |         183 |        0.0007 |         0.8764 |
| MutPred               | True              | False     |             0.5120 |       357 |        0.9002 |             0.8735 |            0.0268 |          72 |        0.1634 |         0.8936 |
| PolyPhen2 (HDIV)      | True              | False     |             0.8589 |       847 |        0.8981 |             0.8640 |            0.0341 |         237 |        0.0050 |         0.8877 |
| MPC                   | True              | False     |             0.6627 |       653 |        0.8934 |             0.8683 |            0.0250 |         170 |        0.0966 |         0.8137 |
| MutationTaster        | True              | False     |             0.9802 |       983 |        0.8261 |             0.8629 |           -0.0367 |         439 |        0.0005 |         0.8144 |
| FATHMM                | True              | False     |             0.8670 |       865 |        0.7336 |             0.8659 |           -0.1323 |         369 |        0.0000 |         0.6904 |

## Reading this

Among the 15 predictors that never saw clinical labels, the strongest per gene is **AlphaMissense** at 0.9494, against 0.8649 for the pooled classifier on the same variants. The pooled classifier is significantly better than 2 of them and significantly worse than 11 (p < 0.05, uncorrected).

Pooling is the better of the two ways to train on this benchmark's labels, and that is all it is. Most established predictors that never saw clinical labels rank variants better per gene, so the recommendation is a statement about how to train a classifier in this regime, not about what a laboratory should use.
