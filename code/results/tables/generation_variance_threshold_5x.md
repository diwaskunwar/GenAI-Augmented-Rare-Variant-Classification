# How far apart are two draws of the same experiment? (ESM2-150M)

4 arms that differ only in the generation seed, each trained and evaluated identically against `esm150m_baseline`. Every number is an AUROC difference from that baseline, so 0 means the synthetic data changed nothing.

## Per-draw deltas

| tier              |   esm150m_threshold_5x_unfiltered |   esm150m_threshold_5x_seed1_unfiltered |   esm150m_threshold_5x_seed2_unfiltered |   esm150m_threshold_5x_seed3_unfiltered |
|:------------------|----------------------------------:|----------------------------------------:|----------------------------------------:|----------------------------------------:|
| ultra_sparse      |                            0.0254 |                                  0.0159 |                                  0.0164 |                                  0.0208 |
| sparse            |                           -0.0395 |                                 -0.0369 |                                 -0.041  |                                 -0.0403 |
| all               |                           -0.0146 |                                 -0.0157 |                                 -0.0183 |                                 -0.0165 |
| macro_per_protein |                            0.0398 |                                  0.0402 |                                  0.0386 |                                  0.0387 |

## Spread

| tier              |   n_draws |   mean_delta |   sd_delta |   min_delta |   max_delta |   range_delta | sign_flips   |
|:------------------|----------:|-------------:|-----------:|------------:|------------:|--------------:|:-------------|
| ultra_sparse      |         4 |       0.0196 |     0.0044 |      0.0159 |      0.0254 |        0.0095 | False        |
| sparse            |         4 |      -0.0394 |     0.0018 |     -0.0410 |     -0.0369 |        0.0042 | False        |
| all               |         4 |      -0.0163 |     0.0016 |     -0.0183 |     -0.0146 |        0.0038 | False        |
| macro_per_protein |         4 |       0.0393 |     0.0008 |      0.0386 |      0.0402 |        0.0016 | False        |

**No tier changes sign across draws.** The direction of the effect is a property of the method rather than of the sample, which is the weaker and more defensible thing to claim.

## Against what the manuscript claims

The largest single-draw effect the manuscript reports is +0.0398. The largest draw-to-draw standard deviation here is 0.0044 (in `ultra_sparse`), so that effect is larger than the noise introduced by resampling the synthetic data.

The claim survives, and this is the measurement that lets the manuscript say so rather than hope so.
