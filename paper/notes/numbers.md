# Where every reported number comes from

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
| pooled +0.0416 vs per-gene −0.0165, ESM2-150M (neighbour, unfiltered) | `results/tables/significance_150m.csv` | `scripts/significance.py --tag significance_150m` |
| pooled +0.0387 vs per-gene −0.0012 (p = 0.99, 107 genes), ESM2-150M (threshold, unfiltered) | same | same |
| threshold unfiltered survives in `sparse` at 150M: +0.0248, p = 0.036, 181 genes | same | same |
| its filtered counterpart falls to +0.0146, p = 0.24 | same | same |
| filtering damps at 150M: neighbour +0.0416 to +0.0136, threshold +0.0387 to +0.0101 | `results/tables/esm150m_arm_comparison_auroc.csv` | `scripts/compare_arms.py` |
| every ultra_sparse gene has 1–3 test variants, median 2 | `data/processed/variants_test.parquet` | `scripts/build_splits.py` |

## The estimator result

| figure | source | regenerate with |
|---|---|---|
| macro per-gene AUROC for all four estimators | `results/tables/pooled_vs_pergene_{8m,150m}.csv` | `scripts/pooled_vs_pergene.py --cold-start N` |
| +0.1729 (CI +0.143 to +0.202, p = 1e-25), 332/105/566 | `results/tables/pooled_vs_pergene_150m.md` | same |
| +0.1245 at ESM2-8M | `results/tables/pooled_vs_pergene_8m.md` | same |
| cold start 0.8422, +0.1296 vs per-gene, +0.0377 vs zero-shot | `results/tables/pooled_vs_pergene_150m.md` | same |
| +0.1431 and +0.1573 on genes with >= 4 test variants | `results/tables/pooled_vs_pergene_150m_min4.md` | `--min-test-variants 4` |
| the restriction leaves only `sparse` genes | `results/tables/pooled_vs_pergene_150m_min4.csv` (`tier` column) | same |
| Spearman −0.018 (p = 0.58) between gene size and gain | `results/tables/gain_vs_size_150m.md` | `scripts/gain_vs_size.py` |

## Baselines

| figure | source | regenerate with |
|---|---|---|
| ESM2-150M: zero-shot 0.8256 macro, per-gene 0.6886 | `results/tables/metrics_esm150m_baseline_full.csv` | `models/train_eval.py --tag esm150m_baseline_full` |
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
| threshold 5x unfiltered, all tiers: +0.0398 over 360 genes, p = 0.0078 | `results/tables/significance_150m_5x.csv` | `STAGES=stats bash train/kaggle_extras_launch.sh --push` |
| threshold 5x unfiltered tiers: +0.0472 (p = 0.063), +0.0344 (p = 0.050) | same | same |
| neighbour 5x unfiltered, all tiers: -0.0010, p = 0.93 | same | same |
| threshold 1x unfiltered at 150M, all tiers: +0.0138, p = 0.245 | `results/tables/significance_150m.csv` | earlier stats run |
| neighbour 1x unfiltered at 150M, all tiers: -0.0108, p = 0.429 | same | same |
| pooled AUROC 0.7713 for threshold 5x against baseline 0.7859 | `results/tables/significance_150m_5x.csv` (`auroc_mean`) | same |
| four draws: ultra-sparse +0.0429 ± 0.0040, range 0.0086 | `results/tables/generation_variance_150m.csv` | same |
| macro per-protein -0.0051 ± 0.0053, sign not stable | same | same |
| classifier families at min 4 held-out variants: 311 genes, 1,447 variants | `results/tables/classifier_families_150m_min4.csv` | `STAGES=families_evaluable ...` |
| pooled minus zero-shot on evaluable genes: p = 0.048 to 0.058 | same | same |

Two corrections belong with these. The Benjamini--Hochberg statement in
Section~3 was computed, not assumed: with twelve tests the first rank requires
p <= 0.00417, so the procedure rejects nothing in that table and neither correction
retains the +0.0398 result. And `seed_sd` is 0.0000 in every significance table because
L-BFGS is deterministic, so that column bounds nothing; the manuscript says so rather
than letting a zero read as a tight interval.
