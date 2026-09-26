# Sensitivity to clinically contested labels

Test variants: **1,665**, of which **127** (7.6%) carry ClinVar `conflicting classifications of pathogenicity`.

`auroc_full` uses the whole test set; `auroc_clean` drops the contested variants. What matters is not the absolute shift but whether the **ordering of arms** is preserved.

| arm          | tier         |   auroc_full |   auroc_clean |   shift |
|:-------------|:-------------|-------------:|--------------:|--------:|
| baseline     | all          |       0.7373 |        0.7343 | -0.0029 |
| baseline     | ultra_sparse |       0.6110 |        0.6145 |  0.0035 |
| baseline     | sparse       |       0.7443 |        0.7286 | -0.0156 |
| neighbour_1x | all          |       0.7736 |        0.7737 |  0.0001 |
| neighbour_1x | ultra_sparse |       0.6747 |        0.6862 |  0.0115 |
| neighbour_1x | sparse       |       0.7373 |        0.7254 | -0.0119 |
| threshold_1x | all          |       0.7490 |        0.7479 | -0.0012 |
| threshold_1x | ultra_sparse |       0.6155 |        0.6122 | -0.0033 |
| threshold_1x | sparse       |       0.7033 |        0.6982 | -0.0051 |

**all: ranking PRESERVED**

- full  : neighbour_1x > threshold_1x > baseline
- clean : neighbour_1x > threshold_1x > baseline

**ultra_sparse: ranking CHANGED**

- full  : neighbour_1x > threshold_1x > baseline
- clean : neighbour_1x > baseline > threshold_1x

  A changed ranking means the comparison between these arms depends on variants whose correct label clinical laboratories dispute. The effect should not be reported without this caveat.

**sparse: ranking PRESERVED**

- full  : baseline > neighbour_1x > threshold_1x
- clean : baseline > neighbour_1x > threshold_1x

