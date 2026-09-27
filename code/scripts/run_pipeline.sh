#!/usr/bin/env bash
# Full experiment pipeline.
#
# Stages 0-3 are CPU-only and run anywhere, including the project laptop. That includes
# the statistics: fitting a logistic regression on features that already exist costs
# seconds, so significance testing belongs on the CPU side even though the features it
# reads came from a GPU.
#
# Stages 4-9 need a GPU and are deliberately NOT run locally: ESM2 on an Intel Mac CPU
# is too slow to be useful and Evo will not run there at all. On a GPU machine,
# `uv sync` reproduces this exact environment, then run the whole file.
#
# Usage:
#   bash scripts/run_pipeline.sh            # everything the current machine can do
#   bash scripts/run_pipeline.sh --gpu      # include the model stages
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."

GPU=0
[[ "${1:-}" == "--gpu" ]] && GPU=1

MODEL="${ESM_MODEL:-esm2_t33_650M_UR50D}"

echo "=== [0/9] test suite (CPU, no model weights) ==="
uv run pytest -q

echo "=== [1/9] splits (CPU) ==="
uv run python scripts/build_splits.py

echo "=== [2/9] ClinVar cross-check + VUS pool (CPU, ~2 min) ==="
uv run python scripts/clinvar_crosscheck.py
uv run python scripts/dataset_stats.py

echo "=== [3/9] label reliability and the deployment set (CPU) ==="
# What laboratories disagree about, and the unlabelled variants the method would be
# pointed at in practice. Both are derived from the cross-check above, so they run here
# rather than waiting on a GPU.
uv run python scripts/contested_analysis.py
uv run python scripts/build_vus_input.py \
  --tiers ultra_sparse sparse --per-protein 20 \
  --out data/processed/vus_input.parquet

if [[ -f data/interim/features_train.npz && -f data/interim/features_test.npz ]]; then
  echo "=== [3b/9] significance tests on existing features (CPU) ==="
  SIG_ARMS=()
  for policy in neighbour threshold; do
    for kind in "" "_filtered"; do
      f="data/interim/features_syn_${policy}_1x${kind}.npz"
      [[ -f "$f" ]] && SIG_ARMS+=("${policy}_1x${kind:-_unfiltered}=$f")
    done
  done
  if (( ${#SIG_ARMS[@]} )); then
    uv run python scripts/significance.py \
      --train data/interim/features_train.npz \
      --test data/interim/features_test.npz \
      --arms "${SIG_ARMS[@]}" --seeds "${SEEDS:-5}" \
      --tag "significance_${ESM_MODEL:-esm2}"
  else
    echo "    no synthetic features on disk yet; skipping"
  fi

  echo "=== [3c/9] per-gene against pooled-across-genes (CPU) ==="
  # Needs no synthetic data at all: it compares two ways of fitting on the real
  # variants, and it is the comparison that produced the paper's only positive
  # recommendation.
  # --cold-start refits once per sampled gene, so it is the expensive part of an
  # otherwise cheap stage. 300 genes is ample for a paired test across genes.
  uv run python scripts/pooled_vs_pergene.py \
    --train data/interim/features_train.npz \
    --test data/interim/features_test.npz \
    --tag pooled_vs_pergene --model "${ESM_MODEL:-ESM2}" \
    --cold-start "${COLD_START:-300}"

  # The same comparison on genes that can actually carry a per-gene AUROC. The paper
  # argues elsewhere that genes with two held-out variants cannot, so resting the
  # estimator result on them would be incoherent; this is the check that it does not.
  uv run python scripts/pooled_vs_pergene.py \
    --train data/interim/features_train.npz \
    --test data/interim/features_test.npz \
    --tag pooled_vs_pergene_min4 --model "${ESM_MODEL:-ESM2}" \
    --min-test-variants 4 --cold-start "${COLD_START:-300}"

  # Whether the gain from pooling tracks how few labels a gene has. A flat answer means
  # the per-gene estimator is wrong rather than merely under-supplied, which is what
  # decides whether adding labels to a gene could have helped at all.
  uv run python scripts/gain_vs_size.py \
    --estimators results/tables/pooled_vs_pergene.csv \
    --tag gain_vs_size --model "${ESM_MODEL:-ESM2}"
fi

if [[ $GPU -eq 0 ]]; then
  echo
  echo "Stopping here: stages 4-9 need a GPU. Re-run with --gpu on a CUDA machine."
  exit 0
fi

echo "=== [4/9] ESM2 features for the real variants ==="
for split in train val test; do
  uv run python models/esm_features.py \
    --variants "data/processed/variants_${split}.parquet" \
    --out "data/interim/features_${split}.npz" \
    --model "$MODEL"
done

echo "=== [5/9] baseline, real data only ==="
uv run python models/train_eval.py \
  --train data/interim/features_train.npz \
  --test  data/interim/features_test.npz \
  --tag baseline

echo "=== [6/9] generate + filter synthetic variants ==="
for policy in neighbour threshold; do
  for ratio in 1 5 20; do
    tag="${policy}_${ratio}x"
    uv run python generation/synthesize.py \
      --train data/processed/variants_train.parquet \
      --out "data/interim/synthetic_${tag}.parquet" \
      --model "$MODEL" --policy "$policy" --ratio "$ratio" \
      --tiers ultra_sparse sparse \
      --exclude data/processed/variants_val.parquet data/processed/variants_test.parquet

    # Unfiltered arm is the synthetic file as generated; filtered arm below.
    uv run python generation/filters.py \
      --synthetic "data/interim/synthetic_${tag}.parquet" \
      --real data/processed/variants_train.parquet \
      --real-features data/interim/features_train.npz \
      --out "data/interim/synthetic_${tag}_filtered.parquet" \
      --filters blosum score_floor
  done
done

echo "=== [7/9] featurise the synthetic sets, retrain, and compare ==="
ARMS=()
for policy in neighbour threshold; do
  for ratio in 1 5 20; do
    tag="${policy}_${ratio}x"
    # The filtered set is a subset of the unfiltered one, so ESM2 runs once per policy
    # and the filtered feature file is derived by row selection.
    uv run python models/esm_features.py \
      --variants "data/interim/synthetic_${tag}.parquet" \
      --out "data/interim/features_syn_${tag}.npz" --model "$MODEL"
    uv run python scripts/subset_features.py \
      --features "data/interim/features_syn_${tag}.npz" \
      --keep "data/interim/synthetic_${tag}_filtered.parquet" \
      --out "data/interim/features_syn_${tag}_filtered.npz"

    for kind in "" "_filtered"; do
      arm="${tag}${kind:-_unfiltered}"
      uv run python models/train_eval.py \
        --train data/interim/features_train.npz \
        --test  data/interim/features_test.npz \
        --augment "data/interim/features_syn_${tag}${kind}.npz" --tag "$arm"
      ARMS+=("$arm")
    done
  done
done

uv run python scripts/compare_arms.py --baseline baseline --arms "${ARMS[@]}"

# The controlled design is what the central claim rests on, and nothing enforces it: the
# two policies receive identical molecules only because the proposal sampler consumes the
# same random draws either way. Verified rather than assumed; a failure stops the run.
for ratio in 1 5 20; do
  a="data/interim/synthetic_neighbour_${ratio}x.parquet"
  b="data/interim/synthetic_threshold_${ratio}x.parquet"
  [[ -f "$a" && -f "$b" ]] || continue
  uv run python scripts/verify_policy_identity.py \
    --a "$a" --b "$b" \
    --a-features "data/interim/features_syn_neighbour_${ratio}x.npz" \
    --b-features "data/interim/features_syn_threshold_${ratio}x.npz" \
    --tag "policy_identity_${ratio}x"
done

echo "=== [8/9] uncertainty on every reported effect ==="
SIG_ARMS=()
for arm in "${ARMS[@]}"; do
  base="${arm%_unfiltered}"; base="${base%_filtered}"
  f="data/interim/features_syn_${base}.npz"
  [[ "$arm" == *_filtered ]] && f="data/interim/features_syn_${base}_filtered.npz"
  [[ -f "$f" ]] && SIG_ARMS+=("$arm=$f")
done
uv run python scripts/significance.py \
  --train data/interim/features_train.npz \
  --test data/interim/features_test.npz \
  --arms "${SIG_ARMS[@]}" --seeds "${SEEDS:-5}" \
  --tag "significance_${ESM_MODEL:-esm2}"

echo "=== [9/9] deployment on real variants of uncertain significance ==="
# The only stage scored against variants nobody has classified, which is the situation
# the method would actually be used in.
# The VUS set is capped at 20 variants per protein, so unlike the labelled splits it can
# actually fill a batch of that size. Same computation, fewer kernel launches.
uv run python models/esm_features.py \
  --variants data/processed/vus_input.parquet \
  --out data/interim/features_vus.npz --model "$MODEL" --batch-size 24
VUS_ARMS=()
for policy in neighbour threshold; do
  for kind in "" "_filtered"; do
    f="data/interim/features_syn_${policy}_1x${kind}.npz"
    [[ -f "$f" ]] && VUS_ARMS+=("${policy}_1x${kind:-_unfiltered}=$f")
  done
done
uv run python scripts/score_vus.py \
  --train data/interim/features_train.npz \
  --vus data/interim/features_vus.npz \
  --vus-table data/processed/vus_input.parquet \
  --arms "${VUS_ARMS[@]}"
