#!/usr/bin/env bash
# Run the remaining ESM2 feature extraction on a Kaggle GPU kernel.
#
#   bash train/kaggle_launch.sh            # push and poll to completion
#   bash train/kaggle_launch.sh --push     # push and return; poll later
#   bash train/kaggle_launch.sh --fetch    # just retrieve a finished run's output
#
# Why Kaggle and not Colab: a kernel runs to completion or to a twelve-hour limit, while
# free Colab reclaims the machine whenever it likes. Five sessions were lost that way
# during this project and the last attempt could not get a machine at all. The work left
# is two feature-extraction passes of roughly two GPU hours, which fits in one kernel.
#
# Credentials come from train/.env (gitignored), which holds KAGGLE_API_TOKEN. Nothing
# here prints it.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE="$(cd "$HERE/.." && pwd)/code"
cd "$HERE"

if [[ ! -f .env ]]; then
  echo "train/.env is missing. It must define KAGGLE_API_TOKEN." >&2
  exit 1
fi
set -a; . ./.env; set +a
export KAGGLE_KEY="${KAGGLE_API_TOKEN:?KAGGLE_API_TOKEN is not set in train/.env}"

kg() { uv run kaggle "$@"; }

USER_SLUG="${KAGGLE_USERNAME:-witcherrr}"
DATASET="${USER_SLUG}/rare-variant-esm-inputs"
KERNEL="${USER_SLUG}/rare-variant-esm-features"
STAGE="$HERE/kaggle_data"
KERNELDIR="$HERE/kaggle_kernel"
OUTDIR="$HERE/kaggle_output"

MODE="${1:-all}"

stage_inputs() {
  # Only the tables that still need features travel. Everything downstream is CPU work
  # that runs on the laptop, so nothing large goes up and nothing large comes back.
  rm -rf "$STAGE"; mkdir -p "$STAGE"
  local missing=0
  for src in "$HERE/artifacts/synthetic_threshold_1x.parquet" \
             "$CODE/data/processed/vus_input.parquet"; do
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
  "title": "rare variant esm inputs",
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
  echo "==> waiting for $DATASET to become available"
  for _ in $(seq 1 30); do
    if kg datasets status "$DATASET" 2>/dev/null | grep -qi "ready"; then
      echo "    dataset ready"
      return 0
    fi
    sleep 10
  done
  echo "    dataset still not ready; pushing anyway" >&2
}

push_kernel() {
  cat > "$KERNELDIR/kernel-metadata.json" <<JSON
{
  "id": "$KERNEL",
  "title": "rare variant esm features",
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

poll() {
  echo "==> polling every 2 min (the kernel keeps running even if this stops)"
  local last=""
  while true; do
    sleep 120
    local status
    status="$(kg kernels status "$KERNEL" 2>&1 | tr -d '\r' || true)"
    [[ "$status" == "$last" ]] || { echo "    $(date +%H:%M:%S) $status"; last="$status"; }
    case "$status" in
      *complete*) echo "==> kernel finished"; return 0 ;;
      *error*|*cancel*)
        echo "==> kernel FAILED" >&2
        kg kernels output "$KERNEL" -p "$OUTDIR" 2>/dev/null || true
        [[ -f "$OUTDIR/rare-variant-esm-features.log" ]] \
          && tail -40 "$OUTDIR/rare-variant-esm-features.log" >&2
        return 1 ;;
    esac
  done
}

fetch() {
  mkdir -p "$OUTDIR"
  echo "==> retrieving output"
  kg kernels output "$KERNEL" -p "$OUTDIR"
  # Drop the feature files where the CPU stages expect to find them.
  local dest="$CODE/data/interim/esm150m"
  mkdir -p "$dest"
  shopt -s nullglob
  for f in "$OUTDIR"/*.npz; do
    cp "$f" "$dest/"
    cp "$f" "$HERE/artifacts/"
    echo "    $(basename "$f") -> $dest ($(du -h "$f" | cut -f1))"
  done
  shopt -u nullglob
}

case "$MODE" in
  --fetch) fetch ;;
  --push)  stage_inputs; push_dataset; wait_for_dataset; push_kernel ;;
  --kernel) push_kernel ;;
  *)       stage_inputs; push_dataset; wait_for_dataset; push_kernel; poll && fetch ;;
esac
