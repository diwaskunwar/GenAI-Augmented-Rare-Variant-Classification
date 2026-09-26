#!/usr/bin/env bash
# Run the full-scale experiment on a free Google Colab GPU.
#
#   bash train/launch.sh                 # T4, full grid
#   GPU=L4 bash train/launch.sh          # pick the accelerator
#   RATIOS=1,5 bash train/launch.sh      # shrink the grid
#   KEEP=1 bash train/launch.sh          # leave the VM up afterwards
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
colab exec -s "$SESSION" <<'PY'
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
  models/esm_features.py \
  models/train_eval.py \
  generation/synthesize.py \
  generation/filters.py
do
  echo "    $f"
  colab upload -s "$SESSION" "$CODE/$f" "$REMOTE_ROOT/$f"
done

# Re-upload any feature files saved from an earlier (reclaimed) session. Feature
# extraction is the expensive stage; restoring it turns a lost session into a resumed
# one. _fetch_artifacts.sh pulls these down while a run is in flight.
if compgen -G "$HERE/artifacts/*.npz" > /dev/null; then
  echo "==> restoring saved feature files"
  for f in "$HERE"/artifacts/*.npz; do
    echo "    $(basename "$f") ($(du -h "$f" | cut -f1))"
    # The Jupyter contents API rejects large bodies (400 Bad Request at ~80 MB), so a
    # failed restore is not fatal: the pipeline recomputes what it cannot restore.
    colab upload -s "$SESSION" "$f" "/content/code/data/interim/$(basename "$f")" \
      || echo "    restore failed (file too large for the contents API); will recompute" >&2
  done
fi

# `colab exec` does not forward the local environment, so the tuning variables travel
# as a JSON file the pipeline reads on startup.
ENVFILE="$(mktemp -t pipeline_env).json"
{
  printf '{'
  first=1
  for var in ESM_MODEL RATIOS POLICIES TIERS MAX_LEN SUBSET_MAX_LEN; do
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
echo "==> polling every 30s (the remote job keeps running even if this stops)"
SEEN=0
while true; do
  sleep 30
  OUT="$(colab exec -s "$SESSION" --timeout 120 -f "$HERE/_poll.py" 2>/dev/null || true)"

  # A free Colab VM can be reclaimed at any time. Swallowing the exec error and
  # continuing meant polling a dead session forever, which is how a four-hour run went
  # unnoticed on 2026-09-09. Treat repeated empty polls as a liveness question and ask
  # the server directly before giving up.
  if [[ -z "$OUT" ]]; then
    EMPTY=$((EMPTY + 1))
    if (( EMPTY >= 3 )); then
      if ! colab sessions 2>/dev/null | grep -q "\[$SESSION\]"; then
        echo "==> session '$SESSION' is GONE (reclaimed or stopped)." >&2
        echo "    Feature extraction checkpoints to <out>.checkpoint.npz, so re-running" >&2
        echo "    this same command resumes rather than restarting from zero." >&2
        exit 2
      fi
      EMPTY=0
    fi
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
    exit 1
  fi
done

echo "==> retrieving results"
mkdir -p "$HERE/results"
colab download -s "$SESSION" /content/results.tar.gz "$HERE/results/results.tar.gz"
tar xzf "$HERE/results/results.tar.gz" -C "$HERE/results"

echo
echo "==> done. Results in train/results/results/"
find "$HERE/results" -name '*.md' -o -name '*.csv' | sort
