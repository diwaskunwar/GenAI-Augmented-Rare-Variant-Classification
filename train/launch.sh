#!/usr/bin/env bash
# Run the full-scale experiment on a free Google Colab GPU.
#
#   bash train/launch.sh                 # T4, full grid
#   GPU=L4 bash train/launch.sh          # pick the accelerator
#   RATIOS=1,5 bash train/launch.sh      # shrink the grid
#   STAGES=vus bash train/launch.sh      # only the deployment stage
#   KEEP=1 bash train/launch.sh          # leave the VM up afterwards
#
# Every stage checks for its own output first, so relaunching after a reclaimed session
# resumes rather than restarting. `supervise.sh` wraps this in that relaunch loop.
#
# Requires a Google account with Colab access. The first `colab` command opens a
# browser for authentication; everything after that is non-interactive.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE="$(cd "$HERE/.." && pwd)/code"

SESSION="${SESSION:-rarevariant}"
GPU="${GPU:-T4}"
REMOTE_ROOT="/content/code"

# `colab` lives in train/'s own uv project: it needs Python >=3.13, while code/ is
# pinned to 3.11 for the Intel-macOS torch wheel. The two cannot share an environment.
colab() { (cd "$HERE" && uv run colab "$@"); }

# The websocket to a Colab kernel drops from time to time ("RuntimeError: Connection was
# lost"), and under `set -e` that would abandon a GPU session that is otherwise healthy --
# the scarcest resource here. Setup calls are cheap and idempotent, so retry them.
retry() {
  local tries="$1"; shift
  local attempt
  for attempt in $(seq 1 "$tries"); do
    if "$@"; then return 0; fi
    echo "    retry $attempt/$tries failed: $*" >&2
    sleep $(( attempt * 10 ))
  done
  return 1
}

# Free Colab allows a single GPU assignment, so re-provisioning while a session is
# already up fails with TooManyAssignmentsError. Reuse the session when it exists.
if colab sessions 2>/dev/null | grep -q "\[$SESSION\]"; then
  echo "==> reusing existing session '$SESSION'"
  REUSED=1
else
  echo "==> provisioning $GPU session '$SESSION'"
  colab new -s "$SESSION" --gpu "$GPU"
  REUSED=0
fi

cleanup() {
  if [[ "${KEEP:-0}" == "1" ]]; then
    echo "==> KEEP=1, leaving session '$SESSION' running (stop it with: colab stop -s $SESSION)"
  else
    echo "==> stopping session '$SESSION'"
    colab stop -s "$SESSION" || true
  fi
}
trap cleanup EXIT

# `colab new` returns as soon as the VM is allocated, but its Jupyter server needs a
# further moment before it will accept a kernel. Without this wait the first exec dies
# with "503 Service Unavailable ... /api/kernels".
echo "==> waiting for the kernel to accept connections"
ready=0
for attempt in $(seq 1 30); do
  if echo 'print("ready")' | colab exec -s "$SESSION" >/dev/null 2>&1; then
    echo "    kernel ready after ${attempt} attempt(s)"
    ready=1
    break
  fi
  sleep 10
done
if [[ "$ready" != "1" ]]; then
  echo "kernel never became ready after 5 minutes" >&2
  exit 1
fi

# Mount Drive so the expensive interim artefacts survive VM reclamation. Free Colab
# takes VMs back without warning; without this, every reclaimed session restarts feature
# extraction from zero, which is how two multi-hour runs were lost.
# Drive is OFF by default: `colab drivemount` blocks on an interactive
# "Press Enter after you have granted access" prompt and then fails with "mount
# failed", which hangs an automated launch. Durability is instead provided by
# _fetch_artifacts.sh, which copies finished feature files to the laptop while the run
# is in flight; launch.sh restores them on the next session. Set DRIVE=1 only from an
# interactive terminal.
if [[ "${DRIVE:-0}" == "1" ]]; then
  echo "==> mounting Google Drive (requires an interactive terminal)"
  colab drivemount -s "$SESSION" || echo "    drivemount failed; using VM-local storage" >&2
fi

echo "==> creating remote directory tree"
retry 4 colab exec -s "$SESSION" --timeout 120 <<'PY'
import pathlib
for d in ("models", "generation", "scripts", "data/raw/proteingym",
          "data/processed", "data/interim", "results/tables", "results/figures"):
    pathlib.Path("/content/code", d).mkdir(parents=True, exist_ok=True)
print("remote tree ready")
PY

echo "==> uploading pipeline source"
for f in \
  scripts/build_splits.py \
  scripts/compare_arms.py \
  scripts/subset_features.py \
  scripts/make_proof_subset.py \
  scripts/build_vus_input.py \
  scripts/score_vus.py \
  scripts/significance.py \
  scripts/pooled_vs_pergene.py \
  scripts/gain_vs_size.py \
  scripts/verify_policy_identity.py \
  models/esm_features.py \
  models/train_eval.py \
  generation/synthesize.py \
  generation/filters.py
do
  echo "    $f"
  colab upload -s "$SESSION" "$CODE/$f" "$REMOTE_ROOT/$f"
done

# The VUS deployment set is derived from ClinVar, which the VM does not download: the
# variant_summary table is ~100 MB compressed and the cross-check that distils it to this
# pool is CPU work already done on the laptop. Uploading the 9 MB result is cheaper than
# repeating the derivation, and guarantees the deployment set is byte-identical to the one
# the manuscript describes.
VUS_POOL="$CODE/data/processed/clinvar_vus_pool.parquet"
if [[ -f "$VUS_POOL" ]]; then
  echo "==> uploading the ClinVar VUS pool ($(du -h "$VUS_POOL" | cut -f1))"
  retry 3 colab upload -s "$SESSION" "$VUS_POOL" \
    "$REMOTE_ROOT/data/processed/clinvar_vus_pool.parquet" \
    || echo "    upload failed; the VUS stage will be skipped remotely" >&2
else
  echo "==> no VUS pool on disk; run scripts/clinvar_crosscheck.py to build it" >&2
fi

# Re-upload any feature files saved from an earlier (reclaimed) session. Feature
# extraction is the expensive stage; restoring it turns a lost session into a resumed
# one. _fetch_artifacts.sh pulls these down while a run is in flight.
# The Jupyter contents API rejects large bodies (400 Bad Request somewhere below 80 MB),
# and a feature file for a mid-sized model comfortably exceeds that. Splitting the file
# and reassembling it on the VM turns "recompute an hour of GPU time" into "upload a few
# chunks", which is the difference between a resumable run and a run that can never
# outlast one session.
CHUNK_BYTES=$((30 * 1024 * 1024))
upload_artifact() {
  local f="$1" name
  name="$(basename "$f")"
  local size
  size=$(wc -c < "$f" | tr -d ' ')
  if (( size <= CHUNK_BYTES )); then
    colab upload -s "$SESSION" "$f" "/content/code/data/interim/$name"
    return
  fi
  local tmp
  tmp="$(mktemp -d)"
  split -b "$CHUNK_BYTES" "$f" "$tmp/$name.part."
  local parts=("$tmp/$name.part."*)
  echo "        split into ${#parts[@]} chunks"
  local part
  for part in "${parts[@]}"; do
    retry 3 colab upload -s "$SESSION" "$part" "/content/code/data/interim/$(basename "$part")" || {
      rm -rf "$tmp"; return 1; }
  done
  rm -rf "$tmp"
  # Reassemble in sorted order, then drop the chunks so a later session does not mistake
  # them for artefacts of its own.
  colab exec -s "$SESSION" --timeout 300 <<PY
import pathlib
d = pathlib.Path("/content/code/data/interim")
parts = sorted(d.glob("$name.part.*"))
target = d / "$name"
with target.open("wb") as out:
    for p in parts:
        out.write(p.read_bytes())
        p.unlink()
print(f"reassembled {target.name} from {len(parts)} chunks: {target.stat().st_size} bytes")
PY
}

if compgen -G "$HERE/artifacts/*.npz" > /dev/null || \
   compgen -G "$HERE/artifacts/*.parquet" > /dev/null; then
  echo "==> restoring saved feature and generation files"
  for f in "$HERE"/artifacts/*.npz "$HERE"/artifacts/*.parquet; do
    [[ -e "$f" ]] || continue
    echo "    $(basename "$f") ($(du -h "$f" | cut -f1))"
    upload_artifact "$f" \
      || echo "    restore failed; the pipeline will recompute this file" >&2
  done
fi

# `colab exec` does not forward the local environment, so the tuning variables travel
# as a JSON file the pipeline reads on startup.
ENVFILE="$(mktemp -t pipeline_env).json"
{
  printf '{'
  first=1
  for var in ESM_MODEL RATIOS POLICIES TIERS MAX_LEN SUBSET_MAX_LEN STAGES VUS_PER_PROTEIN COLD_START SEEDS; do
    value="${!var:-}"
    if [[ -n "$value" ]]; then
      if [[ $first -eq 0 ]]; then printf ','; fi
      printf '"%s":"%s"' "$var" "$value"
      first=0
    fi
  done
  printf '}'
} > "$ENVFILE"

echo "==> pipeline settings"
cat "$ENVFILE"; echo

echo "==> uploading runner and starting it detached"
colab upload -s "$SESSION" "$ENVFILE" /content/pipeline_env.json
colab upload -s "$SESSION" "$HERE/remote_pipeline.py" /content/runner.py
rm -f "$ENVFILE"
colab exec -s "$SESSION" --timeout 120 -f "$HERE/_start.py"

EMPTY=0
ALIVE_CHECK=0
echo "==> polling every 30s (the remote job keeps running even if this stops)"
SEEN=0
while true; do
  sleep 30
  OUT="$(colab exec -s "$SESSION" --timeout 120 -f "$HERE/_poll.py" 2>/dev/null || true)"

  # A free Colab VM can be reclaimed at any time, and the first version of this check only
  # asked the server whether the session still existed after three *empty* polls. A dead
  # session does not poll empty: `colab exec` fails with an error message, which is output,
  # so the counter never advanced and the loop polled a corpse indefinitely. Ask the server
  # directly on a fixed cadence instead, whatever the poll returned.
  ALIVE_CHECK=$((ALIVE_CHECK + 1))
  if (( ALIVE_CHECK % 4 == 0 )); then
    if ! colab sessions 2>/dev/null | grep -q "\[$SESSION\]"; then
      echo "==> session '$SESSION' is GONE (reclaimed or stopped)." >&2
      echo "    Every stage checkpoints and skips completed work, so re-running this" >&2
      echo "    command resumes rather than restarting from zero." >&2
      exit 2
    fi
  fi

  if [[ -z "$OUT" ]]; then
    EMPTY=$((EMPTY + 1))
    continue
  fi
  EMPTY=0

  # Print only lines not shown by a previous poll.
  TOTAL=$(printf '%s\n' "$OUT" | wc -l | tr -d ' ')
  if (( TOTAL > SEEN )); then
    printf '%s\n' "$OUT" | tail -n +$((SEEN + 1)) | grep -v '^@@DONE@@$'
    SEEN=$TOTAL
  fi

  if printf '%s' "$OUT" | grep -q '@@DONE@@'; then
    echo "==> pipeline finished"
    break
  fi
  if printf '%s' "$OUT" | grep -q '@@FAILED@@'; then
    echo "==> pipeline FAILED (traceback above)" >&2
    # A dedicated code, because supervise.sh must tell a traceback (never retry) apart
    # from a dropped connection or a reclaimed VM (always retry).
    exit 9
  fi
done

echo "==> retrieving results"
mkdir -p "$HERE/results"
colab download -s "$SESSION" /content/results.tar.gz "$HERE/results/results.tar.gz"
tar xzf "$HERE/results/results.tar.gz" -C "$HERE/results"

echo
echo "==> done. Results in train/results/results/"
find "$HERE/results" -name '*.md' -o -name '*.csv' | sort
