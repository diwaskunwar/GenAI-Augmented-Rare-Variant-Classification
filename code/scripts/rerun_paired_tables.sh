#!/usr/bin/env bash
# Recompute every paired per-gene table the manuscript reports, on one machine, with one
# version of the test.
#
# Why this exists. The paired tables were first computed across several Kaggle kernels.
# Two things made their p-values and gene counts depend on the run rather than on the
# data: float noise broke ties between genes that moved by the same AUROC step, and a
# few two-variant genes had a pathogenic and a benign score within 1e-12 of each other,
# so which one ranked higher depended on the platform. Both are fixed (paired_test in
# significance.py, SCORE_DECIMALS in train_eval.py). This script reruns every affected
# table so the manuscript quotes one consistent set.
#
# Classifier fitting is deterministic (L-BFGS on a fixed design matrix), so one seed is
# the whole answer; more would only repeat it.
#
# AlphaMissense scores must be joined first (scripts/alphamissense_scores.py); without
# them the external comparison runs and omits that predictor.
#
# Inputs are the feature files fetched from the Kaggle runs:
#   data/kaggle_extras/   ESM2-150M real and synthetic features
#   data/interim/esm650m/ ESM2-650M real and synthetic features
#
#   bash scripts/rerun_paired_tables.sh            # everything
#   bash scripts/rerun_paired_tables.sh 150m       # one scale
set -euo pipefail
cd "$(dirname "$0")/.."

ONLY="${1:-all}"
D150=data/kaggle_extras
D650=data/interim/esm650m
TR150="$D150/features_train.npz"; TE150="$D150/features_test.npz"
TR650="$D650/features_train.npz"; TE650="$D650/features_test.npz"
run() { echo; echo "=== $*"; uv run python "$@"; }
# macOS ships bash 3.2, which has no mapfile.
readarr() { A=(); while IFS= read -r line; do A+=("$line"); done; }

arm150() {  # arm150 <prefix> <policy_ratio[_seedN]> -> name=path pairs, both filters
  local prefix="$1" base="$2"
  echo "${prefix}${base}_unfiltered=$D150/features_syn_${base}.npz"
  echo "${prefix}${base}_filtered=$D150/features_syn_${base}_filtered.npz"
}

if [[ "$ONLY" == all || "$ONLY" == 150m ]]; then
  # The four one-fold arms (Table: replication). Their names carry no scale prefix.
  readarr < <(arm150 "" neighbour_1x; arm150 "" threshold_1x)
  run scripts/significance.py --train "$TR150" --test "$TE150" --seeds 1 \
      --tag significance_150m --arms "${A[@]}"

  # The four five-fold arms (Table: ratio).
  readarr < <(arm150 esm150m_ neighbour_5x; arm150 esm150m_ threshold_5x)
  run scripts/significance.py --train "$TR150" --test "$TE150" --seeds 1 \
      --tag significance_150m_5x --arms "${A[@]}"

  # The whole registered sweep in one test (Table: ratio curve).
  readarr < <(for r in 1x 5x 20x; do for p in neighbour threshold; do
                     arm150 esm150m_ "${p}_${r}"; done; done)
  run scripts/significance.py --train "$TR150" --test "$TE150" --seeds 1 \
      --tag significance_150m_ratio_curve --arms "${A[@]}"

  # The fivefold threshold draws (Table: ratio draws).
  A=("esm150m_threshold_5x_unfiltered=$D150/features_syn_threshold_5x.npz")
  for s in 1 2 3; do
    A+=("esm150m_threshold_5x_seed${s}_unfiltered=$D150/features_syn_threshold_5x_seed${s}.npz")
  done
  run scripts/significance.py --train "$TR150" --test "$TE150" --seeds 1 \
      --tag significance_threshold_5x_draws --arms "${A[@]}"

  # Twentyfold threshold draws, when the redraw kernels have delivered them.
  A=("esm150m_threshold_20x_unfiltered=$D150/features_syn_threshold_20x.npz")
  for s in 1 2 3; do
    f="$D150/features_syn_threshold_20x_seed${s}.npz"
    [[ -f "$f" ]] && A+=("esm150m_threshold_20x_seed${s}_unfiltered=$f")
  done
  if (( ${#A[@]} > 1 )); then
    run scripts/significance.py --train "$TR150" --test "$TE150" --seeds 1 \
        --tag significance_threshold_20x_draws --arms "${A[@]}"
  fi

  # Estimators: per gene, across genes, gene unseen.
  run scripts/pooled_vs_pergene.py --train "$TR150" --test "$TE150" \
      --tag pooled_vs_pergene_150m --model ESM2-150M --cold-start 300
  run scripts/pooled_vs_pergene.py --train "$TR150" --test "$TE150" \
      --tag pooled_vs_pergene_150m_min4 --model ESM2-150M --cold-start 300 \
      --min-test-variants 4

  # The recommended estimator against published predictors.
  run scripts/external_predictors.py --train "$TR150" --test "$TE150" \
      --model ESM2-150M --tag 150m

  # Pooling on top of each label-free predictor, and the gain against gene size.
  run scripts/stack_predictors.py --train "$TR150" --test "$TE150" --model ESM2-150M --tag 150m
  run scripts/gain_vs_size.py --estimators results/tables/pooled_vs_pergene_150m.csv \
      --train "$D150/variants_train.parquet" --tag gain_vs_size_150m --model ESM2-150M

  # When the labels were assigned.
  A=()
  for r in 1x 5x 20x; do for p in neighbour threshold; do
    A+=("esm150m_${p}_${r}_unfiltered=$D150/features_syn_${p}_${r}.npz"); done; done
  run scripts/temporal_sensitivity.py --train "$TR150" --test "$TE150" \
      --model ESM2-150M --arms "${A[@]}"

  # Classifier families take most of an hour; last at this scale.
  run scripts/classifier_families.py --train "$TR150" --test "$TE150" \
      --model ESM2-150M --tag classifier_families_150m
  run scripts/classifier_families.py --train "$TR150" --test "$TE150" \
      --model ESM2-150M --tag classifier_families_150m_min4 --min-test-variants 4
fi

if [[ "$ONLY" == all || "$ONLY" == 650m ]]; then
  # Every arm at ESM2-650M. The neighbour arms are the threshold arms relabelled
  # (scripts/relabel_arm.py): the molecules are identical by construction.
  A=()
  for r in 5x 20x; do for p in neighbour threshold; do
    A+=("esm650m_${p}_${r}_unfiltered=$D650/features_syn_${p}_${r}.npz")
    A+=("esm650m_${p}_${r}_filtered=$D650/features_syn_${p}_${r}_filtered.npz")
  done; done
  run scripts/significance.py --train "$TR650" --test "$TE650" --seeds 1 \
      --tag significance_esm650m_all_arms --arms "${A[@]}"

  run scripts/pooled_vs_pergene.py --train "$TR650" --test "$TE650" \
      --tag pooled_vs_pergene_650m --model ESM2-650M --cold-start 300
  run scripts/pooled_vs_pergene.py --train "$TR650" --test "$TE650" \
      --tag pooled_vs_pergene_650m_min4 --model ESM2-650M --cold-start 300 \
      --min-test-variants 4
  run scripts/external_predictors.py --train "$TR650" --test "$TE650" \
      --model ESM2-650M --tag 650m
  run scripts/stack_predictors.py --train "$TR650" --test "$TE650" --model ESM2-650M --tag 650m
fi

# The C3 census reads the tables above, so it runs last.
run scripts/filtering_pairs.py

echo; echo "ALL DONE"
