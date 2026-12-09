# Where every reported number comes from

> **2026-12-09.** Every paired per-gene table at ESM2-150M and ESM2-650M was recomputed on
> one machine by `code/scripts/rerun_paired_tables.sh`, after two fixes to the test (ties
> broken by float noise; near-tied scores ranked by platform arithmetic). The numbers below
> are those. ESM2-8M tables could not be recomputed: their feature files were not kept.

One line per figure quoted in the manuscript, naming the file that produced it and the
command that regenerates that file. Written because a reviewer asking "where does 0.173
come from?" should get a path, not a recollection, and because several numbers in this
paper changed after a correction and the ones that did not change should be as traceable
as the ones that did.

Tables and figures in the manuscript are generated from these files rather than typed, so
anything in a `\input{sections/05_*_generated}` block is checked by construction. This
list covers the numbers that appear in *prose*.

## Dataset and labels

| figure | source | regenerate with |
|---|---|---|
| median 14 classified variants per protein | `results/tables/dataset_stats.csv` | `scripts/dataset_stats.py` |
| 2,525 proteins, 62,727 variants | `results/tables/dataset_stats.csv` | `scripts/dataset_stats.py` |
| 12.1% of matched variants contested | `data/processed/clinvar_crosscheck.md` | `scripts/clinvar_crosscheck.py` |
| 6,617 contested variants | `data/processed/clinvar_contested.parquet` | `scripts/clinvar_crosscheck.py` |
| 67.3% benign among contested vs 48.2% base | `results/tables/contested_analysis.md` | `scripts/contested_analysis.py` |
| top decile of genes holds 30% of disagreement | `results/tables/contested_analysis.md` | `scripts/contested_analysis.py` |
| contested rate by tier (10.4–13.2%) | `results/tables/contested_analysis.csv` | `scripts/contested_analysis.py` |

## Deployment set

| figure | source | regenerate with |
|---|---|---|
| 626,880 ClinVar VUS in benchmark proteins | `data/processed/clinvar_vus_pool.parquet` | `scripts/clinvar_crosscheck.py` |
| 20,673 wild-type mismatches, 5,347 out of range (4.3%) | `data/processed/vus_input_all_tiers.json` | `scripts/build_vus_input.py` |
| 342,528 of 608,699 within ESM2's 1,022-residue limit (43.7% excluded) | same | same |
| 316,508 scorable over 1,702 proteins | same | same |
| 27,794 sampled over 1,419 proteins | `data/processed/vus_input.json` | `scripts/build_vus_input.py --tiers ultra_sparse sparse --per-protein 20` |

## The label channel

| figure | source | regenerate with |
|---|---|---|
| 49.9% disagreement at ESM2-8M, 2,763 shared variants | `results/tables/policy_identity_8m.csv` | `scripts/verify_policy_identity.py` |
| 30.6% disagreement at ESM2-150M, 10,992 shared variants | `results/tables/policy_identity_150m.csv` | same |
| 81.6% / 73.3% of disagreement one-directional | same two files, `a_pathogenic_share_of_disagreement` | same |
| neighbour 31.4% vs threshold 12.1% pathogenic (150M) | `results/tables/policy_identity_150m.csv` | same |
| training-set prevalence 66.4% (8M subset) vs 44.2% (150M) | `data/processed/proof/variants_train.parquet`, `variants_train.parquet` | `scripts/build_splits.py`, `make_proof_subset.py` |

## The correction

| figure | source | regenerate with |
|---|---|---|
| pooled +0.0637 vs per-gene −0.0241, ESM2-8M | `results/tables/significance.csv` | `scripts/significance.py` |
| 22 improved / 138 unchanged / 27 worsened of 187 | recomputed from `significance.csv` inputs; `n_proteins` counts non-zero differences only | `scripts/significance.py` |
| p = 0.55 | `results/tables/significance.csv` | same |
| two of twelve comparisons significant (+0.0893, +0.0661) | same | same |
| pooled +0.0416 vs per-gene −0.0142 (p = 0.50; 88 of 424 genes changed), ESM2-150M (neighbour, unfiltered) | `results/tables/significance_150m.csv` | `scripts/rerun_paired_tables.sh 150m` |
| pooled +0.0387 vs per-gene +0.0012 (p = 0.86), ESM2-150M (threshold, unfiltered) | same | same |
| threshold unfiltered survives in `sparse` at 150M: +0.0248, p = 0.039, 181 of 579 genes changed | same | same |
| its filtered counterpart falls to +0.0146, p = 0.27 | same | same |
| filtering damps at 150M: neighbour +0.0416 to +0.0136, threshold +0.0387 to +0.0101 | `results/tables/esm150m_arm_comparison_auroc.csv` | `scripts/compare_arms.py` |
| every ultra_sparse gene has 1–3 test variants, median 2 | `data/processed/variants_test.parquet` | `scripts/build_splits.py` |

## The estimator result

| figure | source | regenerate with |
|---|---|---|
| macro per-gene AUROC for all four estimators | `results/tables/pooled_vs_pergene_{8m,150m}.csv` | `scripts/pooled_vs_pergene.py --cold-start N` |
| +0.1739 (CI +0.144 to +0.203, p = 8e-26), 334/105/564; ultra_sparse +0.2028 | `results/tables/pooled_vs_pergene_150m.md` | `scripts/rerun_paired_tables.sh 150m` |
| +0.1245 at ESM2-8M | `results/tables/pooled_vs_pergene_8m.md` | same |
| cold start 0.8422, +0.1296 vs per-gene, +0.0377 vs zero-shot | `results/tables/pooled_vs_pergene_150m.md` | same |
| +0.1431 (p = 8e-9) and cold start +0.1397 (p = 2e-8, all 279 genes) on genes with >= 4 test variants; vs zero-shot +0.0234, p = 0.061 | `results/tables/pooled_vs_pergene_150m_min4.md` | `--min-test-variants 4` |
| the restriction leaves only `sparse` genes | `results/tables/pooled_vs_pergene_150m_min4.csv` (`tier` column) | same |
| Spearman −0.023 (p = 0.48) between gene size and gain; +0.20 at 3 variants, +0.15 at 15 | `results/tables/gain_vs_size_150m.md` | `scripts/gain_vs_size.py --estimators results/tables/pooled_vs_pergene_150m.csv --train data/kaggle_extras/variants_train.parquet` |

## Baselines

| figure | source | regenerate with |
|---|---|---|
| ESM2-150M: zero-shot 0.8256 macro, per-gene 0.6876 | `results/tables/metrics_esm150m_baseline_full.csv` | `models/train_eval.py --tag esm150m_baseline_full` |
| untrained score gains 0.19 from 8M to 150M | `metrics_proof_baseline.csv` and `metrics_esm150m_baseline_full.csv` | `models/train_eval.py` |
| SDHC: 7 train / 2 test variants, 7 synthetic from 3 seed positions | `data/processed/variants_train.parquet`, `data/interim/proof/synthetic_neighbour_1x.parquet` | `scripts/build_splits.py`, `generation/synthesize.py` |

## Deployment (Section 3.9)

Features for the 27,794 variants were extracted on a Kaggle GPU kernel; the analysis is
CPU-only and runs from `results/tables/vus_deployment.csv`.

| figure | source | regenerate with |
|---|---|---|
| 22.1% of calls changed, 4,731 to benign against 1,404 to pathogenic | `results/tables/vus_deployment.csv` | `scripts/score_vus.py --tag vus` |
| median within-gene rank agreement 0.75 (threshold, unfiltered) | same | same |
| zero-shot affinity 0.33 against the baseline's 0.20 | same | same |
| mean top-20% Jaccard 0.500 to 0.684 across arms | same | same |
| per-variant scores with VariationID for clinical review | `results/tables/vus_scores.parquet`, `vus_top_movers.csv` | same |

The overlap column reports the **mean**, not the median: the per-protein cap of twenty
variants makes the top fifth four variants, so the Jaccard index of two four-element sets
takes only five values and its median is 0.6 for every arm. Reporting the median would
have shown four identical numbers and concealed a real spread.

## Fivefold ratio and generation variance (added after the sweep completed)

| number in the prose | file | command that regenerates it |
|---|---|---|
| 54,152 molecules proposed per policy at 5x; 42,090 retained by both | `results/tables/` kernel log; `data/interim/esm150m/synthetic_*_5x*.parquet` | `STAGES=ratio bash train/kaggle_extras_launch.sh --push` |
| 31.2% vs 17.5% labelled pathogenic at 5x | `data/interim/esm150m/synthetic_{neighbour,threshold}_5x.parquet` | same |
| threshold 5x unfiltered, all tiers: +0.0398 over 1,003 evaluable genes (364 changed), p = 0.0070 | `results/tables/significance_150m_5x.csv` | `scripts/rerun_paired_tables.sh 150m` |
| threshold 5x unfiltered tiers: +0.0472 (p = 0.059), +0.0344 (p = 0.046) | same | same |
| neighbour 5x unfiltered, all tiers: -0.0010, p = 0.95 | same | same |
| threshold 1x unfiltered at 150M, all tiers: +0.0148, p = 0.22 | `results/tables/significance_150m.csv` | `scripts/rerun_paired_tables.sh 150m` |
| neighbour 1x unfiltered at 150M, all tiers: -0.0098, p = 0.45 | same | same |
| pooled AUROC 0.7713 for threshold 5x against baseline 0.7859 | `results/tables/significance_150m_5x.csv` (`auroc_mean`) | same |
| four draws: ultra-sparse +0.0429 ± 0.0040, range 0.0086 | `results/tables/generation_variance_150m.csv` | same |
| macro per-protein -0.0051 ± 0.0053, sign not stable | same | same |
| classifier families at min 4 held-out variants: 311 genes, 1,447 variants | `results/tables/classifier_families_150m_min4.csv` | `STAGES=families_evaluable ...` |
| pooled minus zero-shot on evaluable genes: p = 0.001 to 0.066 (two of four families below 0.05) | same | `scripts/rerun_paired_tables.sh 150m` |

Two corrections belong with these. The Benjamini--Hochberg statement in
Section~3 was computed, not assumed: with twelve tests the first rank requires
p <= 0.00417, so the procedure rejects nothing in that table and neither correction
retains the +0.0398 result. And `seed_sd` is 0.0000 in every significance table because
L-BFGS is deterministic, so that column bounds nothing; the manuscript says so rather
than letting a zero read as a tight interval.

## The ratio sweep (recomputed, 36 tests)

| figure | source | regenerate with |
|---|---|---|
| 20x threshold unfiltered: +0.0622 over 1,003 genes (409 changed), p = 0.0001; Pratt p < 0.0001 | `results/tables/significance_150m_ratio_curve.csv` | `scripts/rerun_paired_tables.sh 150m` |
| 20x threshold filtered: +0.0535, p = 0.0005 | same | same |
| 20x threshold redraws: +0.0622, +0.0652, +0.0561, +0.0608 (all tiers, p <= 0.0003 each; every tier p < 0.03 in every draw); pooled AUROC 0.764-0.766 | `results/tables/significance_threshold_20x_draws.csv` | `scripts/rerun_paired_tables.sh 150m` |
| total compute about 83 GPU-hours (redraws 14.6: 5.04, 4.69, 4.88 h) | kernel logs `train/kaggle_extras_output_r20s{1,2,3}/*.log` | -- |
| Bonferroni 0.05/36: 2 pass; Benjamini–Hochberg: 6 of 36 | same | same |
| C4: 9 of 12 series rise; the 3 that turn are neighbour, smallest p 0.43 | same | same |
| fivefold draws: ultra p = 0.059, 0.139, 0.151, 0.088; sparse significant in all four; 116–131 of 424 ultra genes changed | `results/tables/significance_threshold_5x_draws.csv` | same |
| C3 census: pairs, helped/hurt, reduced/flipped/rescued/worse | `results/tables/filtering_pairs.md` | `scripts/filtering_pairs.py` |

## Published predictors

| figure | source | regenerate with |
|---|---|---|
| pooled 0.8615 vs AlphaMissense 0.9494 (87% coverage), PoET 0.9393, TranceptEVE 0.9317, GEMME 0.9267, EVE 0.9237, CADD 0.9191, ESM1b 0.8955 | `results/tables/external_predictors_150m.csv` | `scripts/alphamissense_scores.py` then `scripts/external_predictors.py --tag 150m` |
| pooled significantly worse than 11 of 15 no-clinical-label predictors, better than 2 | `results/tables/external_predictors_150m.md` | same |
| clinical-label ceiling: ClinPred 0.9879 | same | same |
| AlphaMissense join: 2,045 of 2,300 proteins identical sequence; 53,578 of 62,140 variants | `data/raw/alphamissense/benchmark_scores.csv` (log of `alphamissense_scores.py`) | `scripts/alphamissense_scores.py` |
| stacking: helps 10 of 13, hurts none; AlphaMissense +0.0003 (p = 0.93), PoET +0.004 (p = 0.49), TranceptEVE +0.006 (p = 0.26); EVE +0.014 to LRT +0.099 | `results/tables/stacked_predictors_150m.csv` | `scripts/stack_predictors.py --tag 150m` |

## Temporal check

| figure | source | regenerate with |
|---|---|---|
| 2,919 recent variants over 675 genes; older era 13 genes | `results/tables/temporal_sensitivity.md` | `scripts/temporal_sensitivity.py` |
| pooled − per-gene +0.146 (p = 6e-14) recent, +0.165 all dated; vs zero-shot +0.035 (p = 0.005), +0.034 | same | same |
| 20x threshold +0.039 (p = 0.046) recent vs +0.056 (p = 0.001); 5x +0.025 (p = 0.18) vs +0.038 (p = 0.022) | same | same |

## ESM2-650M (recomputed)

| figure | source | regenerate with |
|---|---|---|
| threshold 20x: +0.0257 (p = 0.11) unfiltered, +0.0141 (p = 0.39) filtered; sparse +0.038 (p = 0.019) | `results/tables/significance_esm650m_all_arms.csv` | `scripts/rerun_paired_tables.sh 650m` |
| neighbour 5x +0.0343 (p = 0.006), 20x +0.0279 (p = 0.025); 7 of 8 nominal results are neighbour; 0 of 24 survive Bonferroni or BH | same | same |
| pooled − per-gene +0.2041 (CI +0.176 to +0.233, p = 5e-35); cold start +0.2123 (p = 3e-13); vs zero-shot +0.0108 (p = 0.17) | `results/tables/pooled_vs_pergene_650m.md` | same |
| pooled 0.8971; worse than 6 of 15 label-free predictors, better than 4; AlphaMissense −0.048, PoET −0.042 | `results/tables/external_predictors_650m.md` | same |
| stacking at 650M: helps 7 of 13, hurts none; top five all p > 0.16 | `results/tables/stacked_predictors_650m.csv` | same |
| per-gene macro 0.6930, pooled 0.8971 (trend table) | `results/tables/metrics_esm650m_baseline.csv` | `models/train_eval.py --tag esm650m_baseline` |
