# Clinical benchmark: dataset statistics

- Proteins: **2,300**
- Labelled variants: **62,140** (51.1% pathogenic)
- Median labelled variants per protein: **14**  (the raw ProteinGym release has a median of 12 across all 2,525 proteins; this is higher because `build_splits.py` drops the 225 proteins with fewer than 4 variants)
- Proteins with 10 or fewer labelled variants: **881** (38.3%)
- ClinVar VUS awaiting classification in these proteins: **626,880** across **2,360** proteins (10.1x the labelled set)

## By sparsity tier

| tier         |   proteins |   variants |   frac_pathogenic |   median_variants_per_protein |
|:-------------|-----------:|-----------:|------------------:|------------------------------:|
| ultra_sparse |        881 |       6030 |             0.376 |                         7.000 |
| sparse       |        916 |      16218 |             0.401 |                        16.000 |
| moderate     |        404 |      21305 |             0.506 |                        46.000 |
| rich         |         99 |      18587 |             0.656 |                       151.000 |

The `ultra_sparse` and `sparse` tiers are where augmentation is expected to pay
off; `rich` is the control condition where it should not.
