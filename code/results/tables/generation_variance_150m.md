# How far apart are two draws of the same experiment? (ESM2-150M)

4 arms that differ only in the generation seed, each trained and evaluated identically against `esm150m_baseline`. Every number is an AUROC difference from that baseline, so 0 means the synthetic data changed nothing.

## Per-draw deltas

| tier              |   esm150m_neighbour_1x_unfiltered |   esm150m_neighbour_1x_seed1_unfiltered |   esm150m_neighbour_1x_seed2_unfiltered |   esm150m_neighbour_1x_seed3_unfiltered |
|:------------------|----------------------------------:|----------------------------------------:|----------------------------------------:|----------------------------------------:|
| ultra_sparse      |                            0.0416 |                                  0.0457 |                                  0.0465 |                                  0.0379 |
| sparse            |                           -0.0009 |                                 -0.0023 |                                 -0.0021 |                                 -0.0055 |
| all               |                            0.0199 |                                  0.0195 |                                  0.0197 |                                  0.0149 |
| macro_per_protein |                           -0.0098 |                                 -0.0083 |                                  0.0021 |                                 -0.0043 |

## Spread

| tier              |   n_draws |   mean_delta |   sd_delta |   min_delta |   max_delta |   range_delta | sign_flips   |
|:------------------|----------:|-------------:|-----------:|------------:|------------:|--------------:|:-------------|
| ultra_sparse      |         4 |       0.0429 |     0.0040 |      0.0379 |      0.0465 |        0.0086 | False        |
| sparse            |         4 |      -0.0027 |     0.0020 |     -0.0055 |     -0.0009 |        0.0046 | False        |
| all               |         4 |       0.0185 |     0.0024 |      0.0149 |      0.0199 |        0.0050 | False        |
| macro_per_protein |         4 |      -0.0051 |     0.0053 |     -0.0098 |      0.0021 |        0.0119 | True         |

**The sign is not stable in `macro_per_protein`.** Reran with nothing changed but the random seed, the experiment would have reported augmentation helping in one draw and hurting in another. No claim about direction can rest on a single draw in those tiers.

## Against what the manuscript claims

The largest single-draw effect the manuscript reports is +0.0248. The largest draw-to-draw standard deviation here is 0.0053 (in `macro_per_protein`), so that effect is smaller than the noise introduced by resampling the synthetic data.

The claim survives, and this is the measurement that lets the manuscript say so rather than hope so.
