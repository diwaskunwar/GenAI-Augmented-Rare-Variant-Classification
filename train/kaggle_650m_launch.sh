#!/usr/bin/env bash
# Featurise the real variant splits at ESM2-650M -- the third encoder scale.
#
#   bash train/kaggle_650m_launch.sh --push    # upload inputs and push; poll later
#   bash train/kaggle_650m_launch.sh --fetch   # retrieve a finished run's output
#
# Why this exists separately from kaggle_launch.sh: that kernel is pinned to ESM2-150M
# and to the two tables it had left to featurise. This one takes the variants the 150M
# features already cover, named explicitly in scale_keys.parquet, so the two scales are
# measured on identical variants and the comparison is a comparison.
#
# Credentials come from train/.env (gitignored). Nothing here prints them.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE="$(cd "$HERE/.." && pwd)/code"
cd "$HERE"

[[ -f .env ]] || { echo "train/.env is missing. It must define KAGGLE_API_TOKEN." >&2; exit 1; }
set -a; . ./.env; set +a
export KAGGLE_KEY="${KAGGLE_API_TOKEN:?KAGGLE_API_TOKEN is not set in train/.env}"

kg() { uv run kaggle "$@"; }

USER_SLUG="${KAGGLE_USERNAME:?KAGGLE_USERNAME must be set; the slug decides whose quota runs this}"
DATASET="${USER_SLUG}/rare-variant-650m-inputs"
KERNEL="${USER_SLUG}/rare-variant-650m-features"
STAGE="$HERE/kaggle_650m_data"
KERNELDIR="$HERE/kaggle_650m"
OUTDIR="$HERE/kaggle_650m_output"
MODE="${1:---push}"

stage_inputs() {
  rm -rf "$STAGE"; mkdir -p "$STAGE"
  local missing=0
  for src in "$CODE/data/processed/scale_keys.parquet" \
             "$CODE/data/processed/variants_train.parquet" \
             "$CODE/data/processed/variants_test.parquet"; do
    if [[ -f "$src" ]]; then
      cp "$src" "$STAGE/"
      echo "    staged $(basename "$src") ($(du -h "$src" | cut -f1))"
    else
      echo "    MISSING $src" >&2
      missing=1
    fi
  done
  (( missing == 0 )) || { echo "stage incomplete" >&2; exit 1; }

  cat > "$STAGE/dataset-metadata.json" <<JSON
{
  "title": "rare variant 650m inputs",
  "id": "$DATASET",
  "licenses": [{"name": "CC0-1.0"}]
}
JSON
}

push_dataset() {
  echo "==> uploading inputs as $DATASET"
  if kg datasets status "$DATASET" >/dev/null 2>&1; then
    kg datasets version -p "$STAGE" -m "refresh inputs" --dir-mode zip
  else
    kg datasets create -p "$STAGE" --dir-mode zip
  fi
}

wait_for_dataset() {
  # A kernel pins its dataset version at PUSH time, so the version has to be live first.
  echo "==> waiting for $DATASET to publish scale_keys.parquet"
  for _ in $(seq 1 60); do
    if kg datasets files "$DATASET" 2>/dev/null | grep -q 'scale_keys.parquet'; then
      echo "    ready"; return 0
    fi
    sleep 10
  done
  echo "dataset did not become queryable in ten minutes" >&2; exit 1
}

push_kernel() {
  cat > "$KERNELDIR/kernel-metadata.json" <<JSON
{
  "id": "$KERNEL",
  "title": "rare variant 650m features",
  "code_file": "run.py",
  "language": "python",
  "kernel_type": "script",
  "is_private": true,
  "enable_gpu": true,
  "enable_internet": true,
  "dataset_sources": ["$DATASET"],
  "competition_sources": [],
  "kernel_sources": []
}
JSON
  echo "==> pushing kernel $KERNEL"
  kg kernels push -p "$KERNELDIR"
}

fetch() {
  mkdir -p "$OUTDIR"
  echo "==> retrieving output"
  # --page-size defaults to 20 and the CLI exits 0 having fetched only that first page.
  kg kernels output "$KERNEL" -p "$OUTDIR" --page-size 200
  mkdir -p "$CODE/data/interim/esm650m"
  while IFS= read -r f; do
    cp "$f" "$CODE/data/interim/esm650m/"
    echo "    $(basename "$f") -> data/interim/esm650m ($(du -h "$f" | cut -f1))"
  done < <(find "$OUTDIR" -type f -name '*.npz' -size +0 | awk -F/ '!seen[$NF]++')
  if [[ -f "$OUTDIR/$(basename "$KERNEL").log" ]]; then
    grep -q "ALL DONE" "$OUTDIR/$(basename "$KERNEL").log" \
      && echo "    log says ALL DONE" \
      || echo "    WARNING: the log does not contain ALL DONE; the run did not finish" >&2
  fi
}

case "$MODE" in
  --fetch)  fetch ;;
  --kernel) push_kernel ;;
  *)        stage_inputs; push_dataset; wait_for_dataset; push_kernel ;;
esac
