# Pooling on top of predictors that need no labels (ESM2-150M)

Each row fits the study's pooled classifier with one published predictor's score added as a feature, and compares it gene by gene with that predictor alone, on the variants the predictor covers. `delta` is pooled-with-predictor minus predictor alone; paired Wilcoxon over genes.

| predictor     |   n_genes |   predictor_alone |   pooled_with_predictor |   delta |   n_changed |   p_value |
|:--------------|----------:|------------------:|------------------------:|--------:|------------:|----------:|
| AlphaMissense |       876 |            0.9494 |                  0.9497 |  0.0003 |          41 |    0.9273 |
| PoET          |      1003 |            0.9393 |                  0.9435 |  0.0041 |          68 |    0.4946 |
| TranceptEVE_L |      1003 |            0.9317 |                  0.9381 |  0.0064 |          84 |    0.2630 |
| GEMME         |      1003 |            0.9267 |                  0.9445 |  0.0178 |          76 |    0.0015 |
| EVE           |      1003 |            0.9237 |                  0.9382 |  0.0145 |          96 |    0.0115 |
| CADD          |       991 |            0.9191 |                  0.9443 |  0.0252 |         114 |    0.0001 |
| Provean       |       875 |            0.9008 |                  0.9338 |  0.0331 |          95 |    0.0000 |
| SIFT          |       875 |            0.8975 |                  0.9289 |  0.0313 |         138 |    0.0001 |
| ESM1b         |      1003 |            0.8955 |                  0.9104 |  0.0149 |         118 |    0.0219 |
| SIFT4G        |       935 |            0.8935 |                  0.9200 |  0.0265 |         126 |    0.0001 |
| PrimateAI     |       968 |            0.8495 |                  0.9105 |  0.0610 |         195 |    0.0000 |
| DANN          |       988 |            0.8339 |                  0.9096 |  0.0757 |         216 |    0.0000 |
| LRT           |       934 |            0.8074 |                  0.9064 |  0.0990 |         307 |    0.0000 |

Fitting across genes on top of the predictor helps significantly for 10 of 13 predictors and hurts for 0 (p < 0.05, uncorrected).
