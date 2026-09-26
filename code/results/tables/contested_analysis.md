# What clinical laboratories disagree about

Of **54,673** benchmark variants matched to ClinVar, **6,617** (**12.1%**) carry `conflicting classifications of pathogenicity`: the submitting laboratories do not agree, while the benchmark assigns each a confident binary label.

## The benchmark resolves disagreement toward benign

Among contested variants the benchmark calls **4,450 benign** and **2,167 pathogenic** (67.3% benign). Across all matched variants it is 48.2% benign.

Contested variants are therefore labelled benign **more often** than the benchmark as a whole. That direction matters for this paper: a classifier scored on these variants is rewarded for calling uncertain cases benign, which is the error a clinical laboratory least wants to make.

## Disagreement by ClinVar review status

|   stars |   contested |   all matched |   contested % |
|--------:|------------:|--------------:|--------------:|
|       0 |           0 |            18 |           0   |
|       1 |        6617 |         28334 |          23.4 |
|       2 |           0 |         23700 |           0   |
|       3 |           0 |          2613 |           0   |
|       4 |           0 |             8 |           0   |

Review status runs 0 (no assertion criteria) to 4 (practice guideline). ClinVar assigns 1 star to records with conflicting classifications, so the concentration there is partly definitional rather than purely informative.

## Disagreement concentrates in a minority of genes

Among the 686 genes with at least 20 matched variants, the most contested decile accounts for **30%** of all contested variants.

Highest contested rates:

| gene    |   matched |   contested |   rate |
|:--------|----------:|------------:|-------:|
| CACNA1S |       140 |          79 |  0.564 |
| SH3TC2  |        36 |          19 |  0.528 |
| COL11A2 |       102 |          49 |  0.48  |
| MAP3K7  |        21 |          10 |  0.476 |
| TSC1    |       111 |          52 |  0.468 |
| DARS2   |        20 |           9 |  0.45  |
| SLC6A19 |        20 |           9 |  0.45  |
| PC      |        41 |          18 |  0.439 |
| BMPR2   |        60 |          26 |  0.433 |
| COPA    |        74 |          29 |  0.392 |

Lowest:

| gene   |   matched |   contested |   rate |
|:-------|----------:|------------:|-------:|
| TSEN54 |        23 |           0 |      0 |
| GAMT   |        25 |           0 |      0 |
| MYOC   |        45 |           0 |      0 |
| HRAS   |        30 |           0 |      0 |
| GNB1   |        33 |           0 |      0 |

Disagreement is not uniform noise sprinkled across the benchmark. It clusters, which means a model evaluated mostly on the affected genes is being scored against labels that working laboratories dispute.

## Disagreement by substitution class

| subclass                   |   matched |   contested |   rate |
|:---------------------------|----------:|------------:|-------:|
| basic->polar               |      5078 |         730 |  0.144 |
| basic (within class)       |      2778 |         398 |  0.143 |
| acidic->basic              |      1507 |         200 |  0.133 |
| polar->hydrophobic         |      4977 |         632 |  0.127 |
| acidic->polar              |      1435 |         177 |  0.123 |
| hydrophobic (within class) |     13467 |        1659 |  0.123 |
| acidic (within class)      |       825 |         100 |  0.121 |
| hydrophobic->polar         |      6980 |         844 |  0.121 |

Rates range from 9.0% to 14.4% across classes, so the chemistry of the substitution explains some of the variation but far less than the choice of gene.

## Disagreement by sparsity tier

| tier         |   matched |   contested |   rate |
|:-------------|----------:|------------:|-------:|
| ultra_sparse |      5258 |         547 |  0.104 |
| sparse       |     13702 |        1616 |  0.118 |
| moderate     |     18578 |        2457 |  0.132 |
| rich         |     16645 |        1957 |  0.118 |

The contested rate in `ultra_sparse` proteins (10.4%) is lower than in `rich` proteins (11.8%). This bears directly on the augmentation result: the tier where augmentation appears to help is also the tier whose labels are most settled, which is why the sensitivity analysis matters there and not elsewhere.

