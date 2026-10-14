# Arm comparison (per_protein_logreg_combo)

## AUROC by sparsity tier

| arm                                   | ultra_sparse   | sparse   | all    | macro_per_protein   |
|:--------------------------------------|:---------------|:---------|:-------|:--------------------|
| esm150m_baseline                      | 0.6840         | 0.8377   | 0.7859 | 0.6876              |
| esm150m_neighbour_1x_seed1_filtered   | 0.7026         | 0.8370   | 0.7948 | 0.6833              |
| esm150m_neighbour_1x_seed1_unfiltered | 0.7297         | 0.8354   | 0.8054 | 0.6793              |
| esm150m_neighbour_1x_seed2_filtered   | 0.7036         | 0.8357   | 0.7949 | 0.6839              |
| esm150m_neighbour_1x_seed2_unfiltered | 0.7305         | 0.8355   | 0.8056 | 0.6897              |
| esm150m_neighbour_1x_seed3_filtered   | 0.7022         | 0.8327   | 0.7923 | 0.6859              |
| esm150m_neighbour_1x_seed3_unfiltered | 0.7219         | 0.8321   | 0.8008 | 0.6833              |
| esm150m_neighbour_1x_unfiltered       | 0.7256         | 0.8367   | 0.8058 | 0.6778              |
| esm150m_neighbour_5x_filtered         | 0.7214         | 0.8382   | 0.8036 | 0.6848              |
| esm150m_neighbour_5x_unfiltered       | 0.7277         | 0.8384   | 0.8065 | 0.6866              |
| esm150m_neighbour_20x_filtered        | 0.7303         | 0.8390   | 0.8081 | 0.6941              |
| esm150m_neighbour_20x_unfiltered      | 0.7330         | 0.8391   | 0.8089 | 0.6958              |
| esm150m_threshold_1x_unfiltered       | 0.7228         | 0.8202   | 0.7909 | 0.7024              |
| esm150m_threshold_5x_filtered         | 0.7050         | 0.7952   | 0.7669 | 0.7111              |
| esm150m_threshold_5x_unfiltered       | 0.7094         | 0.7982   | 0.7713 | 0.7273              |
| esm150m_threshold_20x_filtered        | 0.7022         | 0.7886   | 0.7626 | 0.7416              |
| esm150m_threshold_20x_unfiltered      | 0.7034         | 0.7912   | 0.7643 | 0.7498              |

## Change against `esm150m_baseline`

| arm                                   | ultra_sparse   | sparse   | all     | macro_per_protein   |
|:--------------------------------------|:---------------|:---------|:--------|:--------------------|
| esm150m_neighbour_1x_seed1_filtered   | +0.0186        | -0.0006  | +0.0089 | -0.0042             |
| esm150m_neighbour_1x_seed1_unfiltered | +0.0457        | -0.0023  | +0.0195 | -0.0083             |
| esm150m_neighbour_1x_seed2_filtered   | +0.0196        | -0.0019  | +0.0090 | -0.0037             |
| esm150m_neighbour_1x_seed2_unfiltered | +0.0465        | -0.0021  | +0.0197 | +0.0021             |
| esm150m_neighbour_1x_seed3_filtered   | +0.0181        | -0.0050  | +0.0064 | -0.0017             |
| esm150m_neighbour_1x_seed3_unfiltered | +0.0379        | -0.0055  | +0.0149 | -0.0043             |
| esm150m_neighbour_1x_unfiltered       | +0.0416        | -0.0009  | +0.0199 | -0.0098             |
| esm150m_neighbour_5x_filtered         | +0.0374        | +0.0005  | +0.0177 | -0.0027             |
| esm150m_neighbour_5x_unfiltered       | +0.0437        | +0.0007  | +0.0206 | -0.0010             |
| esm150m_neighbour_20x_filtered        | +0.0463        | +0.0013  | +0.0222 | +0.0065             |
| esm150m_neighbour_20x_unfiltered      | +0.0490        | +0.0015  | +0.0230 | +0.0083             |
| esm150m_threshold_1x_unfiltered       | +0.0388        | -0.0174  | +0.0050 | +0.0148             |
| esm150m_threshold_5x_filtered         | +0.0210        | -0.0425  | -0.0190 | +0.0235             |
| esm150m_threshold_5x_unfiltered       | +0.0254        | -0.0395  | -0.0146 | +0.0398             |
| esm150m_threshold_20x_filtered        | +0.0182        | -0.0491  | -0.0233 | +0.0540             |
| esm150m_threshold_20x_unfiltered      | +0.0194        | -0.0465  | -0.0216 | +0.0622             |

