#!/usr/bin/env bash
# Full experiment pipeline.
#
# Stages 1-2 are CPU-only and run anywhere, including the project laptop.
# Stages 3-6 need a GPU and are deliberately NOT run locally: ESM2 on an Intel Mac CPU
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

echo "=== [0/6] test suite (CPU, no model weights) ==="
uv run pytest -q

echo "=== [1/6] splits (CPU) ==="
uv run python scripts/build_splits.py

echo "=== [2/6] ClinVar cross-check + VUS pool (CPU, ~2 min) ==="
uv run python scripts/clinvar_crosscheck.py
uv run python scripts/dataset_stats.py

if [[ $GPU -eq 0 ]]; then
  echo
  echo "Stopping here: stages 3-6 need a GPU. Re-run with --gpu on a CUDA machine."
  exit 0
fi

echo "=== [3/6] ESM2 features for the real variants ==="
for split in train val test; do
  uv run python models/esm_features.py \
    --variants "data/processed/variants_${split}.parquet" \
    --out "data/interim/features_${split}.npz" \
    --model "$MODEL"
done

echo "=== [4/6] baseline, real data only ==="
uv run python models/train_eval.py \
  --train data/interim/features_train.npz \
  --test  data/interim/features_test.npz \
  --tag baseline

echo "=== [5/6] generate + filter synthetic variants ==="
for policy in neighbour threshold; do
  for ratio in 1 5 20; do
    tag="${policy}_${ratio}x"
    uv run python generation/synthesize.py \
      --train data/processed/variants_train.parquet \
      --out "data/interim/synthetic_${tag}.parquet" \
      --model "$MODEL" --policy "$policy" --ratio "$ratio" \
      --tiers ultra_sparse sparse

    # Unfiltered arm is the synthetic file as generated; filtered arm below.
    uv run python generation/filters.py \
      --synthetic "data/interim/synthetic_${tag}.parquet" \
      --real data/processed/variants_train.parquet \
      --real-features data/interim/features_train.npz \
      --out "data/interim/synthetic_${tag}_filtered.parquet" \
      --filters blosum score_floor
  done
done

echo "=== [6/6] featurise the synthetic sets, retrain, and compare ==="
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
