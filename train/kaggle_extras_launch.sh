#!/usr/bin/env bash
# Run the remaining research items on a Kaggle GPU.
#
#   bash train/kaggle_extras_launch.sh            # push and poll to completion
#   bash train/kaggle_extras_launch.sh --push     # push and return; poll later
#   bash train/kaggle_extras_launch.sh --fetch    # retrieve a finished run's output
#
# STAGES=families            bash train/kaggle_extras_launch.sh --push   # just one stage
# STAGES=families,seeds,ratio ...                                        # the default
#
# Unlike the feature-extraction kernel, this one uploads the repository's own scripts and
# invokes them, so what runs on the GPU is the code the local test suite covers. The
# dataset therefore carries a tarball of models/, generation/ and scripts/ alongside the
# splits and the ESM2-150M real features.
#
# Credentials come from train/.env (gitignored), which holds KAGGLE_API_TOKEN. Nothing
# here prints it.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
CODE="$ROOT/code"
cd "$HERE"

if [[ ! -f .env ]]; then
  echo "train/.env is missing. It must define KAGGLE_API_TOKEN." >&2
  exit 1
fi
# train/.env holds several accounts as repeated KAGGLE_API_TOKEN/KAGGLE_USERNAME pairs.
# Sourcing it does not select one: the shell applies every assignment and the last
# uncommented pair wins, silently, so a run can land on an account nobody chose. Name it
# with ACCOUNT instead; sourcing stays as the fallback for a single-account .env.
if [[ -n "${ACCOUNT:-}" ]]; then
  eval "$(bash "$HERE/kaggle_account.sh" "$ACCOUNT")"
else
  set -a; . ./.env; set +a
fi
export KAGGLE_KEY="${KAGGLE_API_TOKEN:?KAGGLE_API_TOKEN is not set in train/.env}"

kg() { uv run kaggle "$@"; }

USER_SLUG="${KAGGLE_USERNAME:-witcherrr}"
DATASET="${USER_SLUG}/rare-variant-extras-inputs"
# KERNEL_TAG gives a run its own kernel, so independent stages (one twentyfold draw each)
# can run at the same time instead of one push replacing the other.
KERNEL_NAME="rare-variant-extras${KERNEL_TAG:+-$KERNEL_TAG}"
KERNEL="${USER_SLUG}/${KERNEL_NAME}"
STAGE="$HERE/kaggle_extras_data"
KERNELDIR="$HERE/kaggle_extras"
OUTDIR="$HERE/kaggle_extras_output${KERNEL_TAG:+_$KERNEL_TAG}"
STAGES="${STAGES:-families,seeds,ratio}"
# Which encoder's features this run trains on. It selects the staging directory below
# and every path and arm tag inside the kernel, so the two scales cannot mix in a table.
SCALE="${SCALE:-esm150m}"

MODE="${1:-all}"

stage_inputs() {
  rm -rf "$STAGE"; mkdir -p "$STAGE"

  # The scripts travel as a tarball so the kernel can run them unmodified. data/ and
  # external/ are excluded: the first is staged separately and the second is vendored
  # upstream code the kernel installs from pip instead.
  # COPYFILE_DISABLE stops macOS tar writing an AppleDouble `._name` beside every file;
  # Kaggle unpacks the archive on upload, so those sidecars would otherwise land in the
  # source tree on the kernel.
  COPYFILE_DISABLE=1 tar -czf "$STAGE/code.tar.gz" -C "$CODE" \
    --exclude='__pycache__' --exclude='*.pyc' --exclude='._*' \
    models generation scripts
  echo "    staged code.tar.gz ($(du -h "$STAGE/code.tar.gz" | cut -f1))"

  local missing=0
  for src in "$CODE/data/processed/variants_train.parquet" \
             "$CODE/data/processed/variants_val.parquet" \
             "$CODE/data/processed/variants_test.parquet" \
             "$CODE/data/interim/$SCALE/features_train.npz" \
             "$CODE/data/interim/$SCALE/features_test.npz"; do
    if [[ -f "$src" ]]; then
      cp "$src" "$STAGE/"
      echo "    staged $(basename "$src") ($(du -h "$src" | cut -f1))"
    else
      echo "    MISSING $src" >&2
      missing=1
    fi
  done
  (( missing == 0 )) || { echo "stage incomplete" >&2; exit 1; }

  # The training stage needs the synthetic arms themselves, which the generation kernels
  # produced and this machine now holds. They are several hundred megabytes and are
  # useless to a generation kernel, so they travel only when asked for:
  #   STAGE_SYN=1 STAGES=train_arms bash train/kaggle_extras_launch.sh --push
  # One megabyte, and the stage that needs it (temporal) is otherwise a late discovery:
  # v11 lost a fifteen-hour run to its absence. Cheaper to send it every time.
  if [[ -f "$CODE/data/processed/clinvar_overlap.parquet" ]]; then
    cp "$CODE/data/processed/clinvar_overlap.parquet" "$STAGE/"
    echo "    staged clinvar_overlap.parquet (1M)"
  fi

  if [[ "${STAGE_SYN:-0}" == "1" ]]; then
    local staged=0
    shopt -s nullglob
    for src in "$CODE"/data/interim/$SCALE/features_syn_*.npz \
               "$CODE"/data/interim/$SCALE/synthetic_*_filtered.parquet; do
      # The filtered feature files are derived on the kernel by row selection, so sending
      # them would upload hundreds of megabytes the kernel is about to recompute anyway.
      [[ "$(basename "$src")" == features_syn_*_filtered.npz ]] && continue
      cp "$src" "$STAGE/"
      echo "    staged $(basename "$src") ($(du -h "$src" | cut -f1))"
      staged=$(( staged + 1 ))
    done
    shopt -u nullglob
    (( staged > 0 )) || { echo "    STAGE_SYN=1 but no synthetic arms on disk" >&2; exit 1; }

    # The metric files each arm's training produced. Kilobytes, and without them the
    # stats stage would have to refit every arm just to re-read numbers it already has.
    shopt -s nullglob
    for src in "$CODE"/results/tables/metrics_${SCALE}_*.csv; do
      cp "$src" "$STAGE/"
    done
    # The protein/mutant to VariationID crosswalk, for the temporal stage. Under a
    # megabyte; the 422 MB ClinVar summary it joins against is fetched on the kernel.
    :  # clinvar_overlap.parquet is staged unconditionally, above this block
    shopt -u nullglob
  fi

  cat > "$STAGE/dataset-metadata.json" <<JSON
{
  "title": "rare variant extras inputs",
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
  # A kernel pins its dataset version at PUSH time, not at execution, so the new version
  # has to be fully live before push_kernel runs. `datasets status` is no use here: it
  # answers "ready" about the version that already existed, which is how a run once
  # mounted the previous version, found no synthetic arms and failed in seconds after a
  # 1.2 GB upload and a seventy-minute queue.
  #
  # The only trustworthy signal is the new file itself appearing in the version listing.
  # The largest staged file is the sentinel because it finishes uploading last.
  local sentinel size
  sentinel="$(ls -S "$STAGE" | head -1)"
  size="$(stat -f %z "$STAGE/$sentinel" 2>/dev/null || stat -c %s "$STAGE/$sentinel")"
  echo "==> waiting for $DATASET to publish $sentinel ($size bytes)"
  for _ in $(seq 1 120); do
    if kg datasets files "$DATASET" --page-size 200 2>/dev/null | tr -d '\r' \
         | grep -q "^${sentinel}[[:space:]]\+${size}[[:space:]]"; then
      echo "    dataset version is live"; return 0
    fi
    sleep 15
  done
  echo "    $sentinel never appeared in the dataset listing; refusing to push a kernel" >&2
  echo "    that would silently mount the previous version" >&2
  exit 1
}

push_kernel() {
  # Kaggle does not carry the caller's environment into a kernel, so STAGES is baked into
  # a copy of the script at push time rather than exported. The copy is what gets pushed;
  # the committed run.py keeps its own default.
  local build="$HERE/.kaggle_extras_build${KERNEL_TAG:+_$KERNEL_TAG}"
  rm -rf "$build"; mkdir -p "$build"
  sed -e "s|^STAGES = os.environ.get(\"STAGES\", \"[^\"]*\")|STAGES = os.environ.get(\"STAGES\", \"$STAGES\")|" \
      -e "s|^SCALE = os.environ.get(\"SCALE\", \"[^\"]*\")|SCALE = os.environ.get(\"SCALE\", \"$SCALE\")|" \
    "$KERNELDIR/run.py" > "$build/run.py"
  grep -q "\"$STAGES\"" "$build/run.py" || {
    echo "failed to set STAGES in the kernel script" >&2; exit 1; }
  grep -q "^SCALE = os.environ.get(\"SCALE\", \"$SCALE\")" "$build/run.py" || {
    echo "failed to set SCALE in the kernel script" >&2; exit 1; }
  echo "    baked STAGES=$STAGES SCALE=$SCALE"
  KERNELDIR="$build"

  # The title must match the id's slug, or Kaggle resolves the push to a different kernel
  # and every run reports "version 1".
  cat > "$KERNELDIR/kernel-metadata.json" <<JSON
{
  "id": "$KERNEL",
  "title": "${KERNEL_NAME//-/ }",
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
  echo "==> pushing kernel $KERNEL (stages: $STAGES)"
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
        return 1 ;;
    esac
  done
}

fetch() {
  mkdir -p "$OUTDIR"
  echo "==> retrieving output"
  # --page-size is 20 by default and the CLI exits 0 having silently fetched only the
  # first page. The twentyfold run published more than fifty files, so a plain call
  # returned three of them and reported success; the missing ones were discovered only
  # because a 0-byte .npz stood out. 200 is the documented maximum.
  kg kernels output "$KERNEL" -p "$OUTDIR" --page-size 200

  # A kernel's output arrives under the paths it wrote, so an artefact can land at
  # "$OUTDIR/x.npz" or "$OUTDIR/code/data/interim/<scale>/x.npz" depending on where the
  # stage put it. A flat glob silently skips the nested copy.
  while IFS= read -r f; do
    cp "$f" "$CODE/data/interim/$SCALE/"
    cp "$f" "$HERE/artifacts/"
    echo "    $(basename "$f") -> data/interim/$SCALE ($(du -h "$f" | cut -f1))"
  done < <(find "$OUTDIR" -type f \( -name '*.npz' -o -name '*.parquet' \) -size +0 |
           awk -F/ '!seen[$NF]++')

  while IFS= read -r f; do
    cp "$f" "$CODE/results/tables/"
    echo "    $(basename "$f") -> results/tables"
  done < <(find "$OUTDIR" -type f \( -name '*.csv' -o -name '*.md' -o -name '*.json' \) -size +0 |
           awk -F/ '!seen[$NF]++')

  # An empty file is what a truncated page leaves behind, and it would otherwise be
  # copied over a good local artefact.
  local empty
  empty=$(find "$OUTDIR" -type f -empty | wc -l | tr -d ' ')
  if [[ "$empty" != "0" ]]; then
    echo "    WARNING: $empty empty file(s) in the output; the fetch was truncated" >&2
    find "$OUTDIR" -type f -empty -exec echo "      {}" \; >&2
  fi

  # The status is not evidence; the log is. A run that raised SystemExit has reported
  # COMPLETE on this project before.
  if [[ -f "$OUTDIR/$(basename "$KERNEL").log" ]]; then
    if grep -q "ALL DONE" "$OUTDIR/$(basename "$KERNEL").log"; then
      echo "    log says ALL DONE"
    else
      echo "    WARNING: the log does not contain ALL DONE; the run did not finish" >&2
    fi
  fi
}

case "$MODE" in
  --fetch)  fetch ;;
  --push)   stage_inputs; push_dataset; wait_for_dataset; push_kernel ;;
  --kernel) push_kernel ;;
  *)        stage_inputs; push_dataset; wait_for_dataset; push_kernel; poll && fetch ;;
esac
