# Pooling on top of predictors that need no labels (ESM2-650M)

Each row fits the study's pooled classifier with one published predictor's score added as a feature, and compares it gene by gene with that predictor alone, on the variants the predictor covers. `delta` is pooled-with-predictor minus predictor alone; paired Wilcoxon over genes.

| predictor     |   n_genes |   predictor_alone |   pooled_with_predictor |   delta |   n_changed |   p_value |
|:--------------|----------:|------------------:|------------------------:|--------:|------------:|----------:|
| AlphaMissense |       876 |            0.9494 |                  0.9440 | -0.0054 |          70 |    0.4099 |
| PoET          |      1003 |            0.9393 |                  0.9311 | -0.0082 |          95 |    0.1612 |
| TranceptEVE_L |      1003 |            0.9317 |                  0.9256 | -0.0061 |         114 |    0.4516 |
| GEMME         |      1003 |            0.9267 |                  0.9321 |  0.0054 |         102 |    0.3507 |
| EVE           |      1003 |            0.9237 |                  0.9314 |  0.0077 |         133 |    0.2533 |
| CADD          |       991 |            0.9191 |                  0.9350 |  0.0159 |         139 |    0.0297 |
| Provean       |       875 |            0.9008 |                  0.9211 |  0.0203 |         131 |    0.0088 |
| SIFT          |       875 |            0.8975 |                  0.9275 |  0.0300 |         157 |    0.0005 |
| ESM1b         |      1003 |            0.8955 |                  0.9072 |  0.0117 |         135 |    0.0864 |
| SIFT4G        |       935 |            0.8935 |                  0.9161 |  0.0226 |         158 |    0.0062 |
| PrimateAI     |       968 |            0.8495 |                  0.9199 |  0.0703 |         220 |    0.0000 |
| DANN          |       988 |            0.8339 |                  0.9168 |  0.0830 |         260 |    0.0000 |
| LRT           |       934 |            0.8074 |                  0.9076 |  0.1003 |         325 |    0.0000 |

Fitting across genes on top of the predictor helps significantly for 7 of 13 predictors and hurts for 0 (p < 0.05, uncorrected).
