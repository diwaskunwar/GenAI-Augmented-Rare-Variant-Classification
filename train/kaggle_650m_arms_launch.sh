#!/usr/bin/env bash
# Featurise one shard of a synthetic arm at ESM2-650M.
#
#   ACCOUNT=amis.isha ARM=threshold_5x SHARD=0 SHARDS=3 \
#     bash train/kaggle_650m_arms_launch.sh --push
#   ACCOUNT=amis.isha ARM=threshold_5x SHARD=0 SHARDS=3 \
#     bash train/kaggle_650m_arms_launch.sh --fetch
#
# A Kaggle session caps at twelve hours and these arms do not fit one: 54,152 variants
# at fivefold and 138,184 at twentyfold, against 14,857 for the real splits. Each push
# does one shard, so each run finishes and publishes instead of being killed holding
# everything it computed. Shards are independent, so they can run on different accounts
# at the same time.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE="$(cd "$HERE/.." && pwd)/code"
cd "$HERE"

ARM="${ARM:-threshold_5x}"
SHARD="${SHARD:-0}"
SHARDS="${SHARDS:-3}"

# Which account pays is explicit. train/.env holds several and sourcing it would hand the
# run to whichever pair happens to be last and uncommented.
eval "$(bash "$HERE/kaggle_account.sh" "${ACCOUNT:?set ACCOUNT to a username; see kaggle_account.sh --list}")"

kg() { uv run kaggle "$@"; }

DATASET="${KAGGLE_USERNAME}/rare-variant-650m-arm-${ARM//_/-}"
KERNEL="${KAGGLE_USERNAME}/rare-variant-650m-arm-${ARM//_/-}-s${SHARD}"
STAGE="$HERE/kaggle_650m_arms_data"
KERNELSRC="$HERE/kaggle_650m_arms"
# Each shard bakes its index into a copy of run.py. Sharing one directory would let
# two concurrent pushes overwrite each other's index and send the same shard twice.
KERNELDIR="$HERE/.kaggle_650m_arms_build/${ARM}_s${SHARD}"
OUTDIR="$HERE/kaggle_650m_arms_output/${ARM}_s${SHARD}"
MODE="${1:---push}"

stage_inputs() {
  rm -rf "$STAGE"; mkdir -p "$STAGE"
  local src="$CODE/data/interim/esm150m/synthetic_${ARM}.parquet"
  [[ -f "$src" ]] || { echo "MISSING $src" >&2; exit 1; }
  cp "$src" "$STAGE/"
  echo "    staged $(basename "$src") ($(du -h "$src" | cut -f1))"
  cat > "$STAGE/dataset-metadata.json" <<JSON
{
  "title": "rare variant 650m arm ${ARM}",
  "id": "$DATASET",
  "licenses": [{"name": "CC0-1.0"}]
}
JSON
}

push_dataset() {
  echo "==> uploading inputs as $DATASET"
  local out
  if kg datasets status "$DATASET" >/dev/null 2>&1; then
    out=$(kg datasets version -p "$STAGE" -m "refresh inputs" --dir-mode zip 2>&1) || true
  else
    out=$(kg datasets create -p "$STAGE" --dir-mode zip 2>&1) || true
  fi
  echo "$out" | grep -va '^[[:space:]]*[0-9]*%' | tail -3

  # The CLI uploads the file, prints the failure, and exits 0. Without this the next step
  # polls ten minutes for a dataset that was never created -- which is how "Invalid Owner
  # Id" presented as a hang rather than as an error.
  if echo "$out" | grep -qi 'error\|invalid\|denied\|forbidden'; then
    echo "dataset creation failed for $DATASET; not waiting for it to appear" >&2
    echo "  if this says Invalid Owner Id, KAGGLE_USERNAME is not this account's slug" >&2
    exit 1
  fi
  echo "==> waiting for $DATASET to publish"
  for _ in $(seq 1 60); do
    kg datasets files "$DATASET" 2>/dev/null | grep -q "synthetic_${ARM}.parquet" && { echo "    ready"; return 0; }
    sleep 10
  done
  echo "dataset did not become queryable in ten minutes" >&2; exit 1
}

push_kernel() {
  rm -rf "$KERNELDIR"; mkdir -p "$KERNELDIR"
  cp "$KERNELSRC/run.py" "$KERNELDIR/run.py"

  # Kaggle drops the caller's environment, so the shard is baked into the script and
  # verified before the push rather than discovered wrong an hour into the run.
  python3 - "$KERNELDIR/run.py" "$ARM" "$SHARD" "$SHARDS" <<'PY'
import re, sys
path, arm, shard, shards = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
s = open(path).read()
s = re.sub(r'^ARM = ".*"$', f'ARM = "{arm}"', s, count=1, flags=re.M)
s = re.sub(r'^SHARD = \d+$', f'SHARD = {shard}', s, count=1, flags=re.M)
s = re.sub(r'^SHARDS = \d+$', f'SHARDS = {shards}', s, count=1, flags=re.M)
open(path, "w").write(s)
PY
  grep -q "^ARM = \"$ARM\"$"   "$KERNELDIR/run.py" || { echo "ARM not baked" >&2; exit 1; }
  grep -q "^SHARD = $SHARD$"   "$KERNELDIR/run.py" || { echo "SHARD not baked" >&2; exit 1; }
  grep -q "^SHARDS = $SHARDS$" "$KERNELDIR/run.py" || { echo "SHARDS not baked" >&2; exit 1; }
  echo "    baked ARM=$ARM SHARD=$SHARD SHARDS=$SHARDS"

  cat > "$KERNELDIR/kernel-metadata.json" <<JSON
{
  "id": "$KERNEL",
  "title": "rare variant 650m arm ${ARM} s${SHARD}",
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
  kg kernels output "$KERNEL" -p "$OUTDIR" --page-size 200
  mkdir -p "$CODE/data/interim/esm650m"
  while IFS= read -r f; do
    cp "$f" "$CODE/data/interim/esm650m/"
    echo "    $(basename "$f") -> data/interim/esm650m ($(du -h "$f" | cut -f1))"
  done < <(find "$OUTDIR" -type f -name '*.npz' -size +0 | awk -F/ '!seen[$NF]++')
}

case "$MODE" in
  --fetch)  fetch ;;
  --kernel) push_kernel ;;
  *)        stage_inputs; push_dataset; push_kernel ;;
esac
