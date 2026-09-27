#!/usr/bin/env bash
# Keep relaunching the Colab run until the pipeline finishes.
#
#   bash train/supervise.sh                       # default grid, up to 12 attempts
#   ATTEMPTS=20 STAGES=vus bash train/supervise.sh
#
# Why this exists: free Colab reclaims a VM without warning, and it did so five times
# during this project -- once after four hours. `launch.sh` now exits 2 when its session
# disappears, and every pipeline stage skips work whose output is already on disk, so a
# relaunch resumes instead of restarting. This script closes the loop: it relaunches,
# and it stops when either the pipeline reports success or two consecutive attempts make
# no measurable progress.
#
# Progress is measured by the artefacts rescued to train/artifacts/ by the background
# fetcher, because those are what survive a reclamation. An attempt that produces no new
# bytes there has bought nothing, and repeating it forever would only burn quota.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SESSION="${SESSION:-rarevariant}"
ATTEMPTS="${ATTEMPTS:-12}"
COOLDOWN="${COOLDOWN:-120}"
LOG="$HERE/supervise.log"

export SESSION

artifact_bytes() {
  # `du -cb` is GNU-only; sum with wc -c so this works on macOS as well.
  if compgen -G "$HERE/artifacts/*.npz" > /dev/null; then
    cat "$HERE"/artifacts/*.npz | wc -c | tr -d ' '
  else
    echo 0
  fi
}

stalled=0
refused_count=0
for attempt in $(seq 1 "$ATTEMPTS"); do
  before="$(artifact_bytes)"
  echo "=== attempt $attempt/$ATTEMPTS at $(date '+%Y-%m-%d %H:%M:%S') (rescued: $before bytes)" \
    | tee -a "$LOG"

  # The fetcher polls the VM and copies finished feature files down while the run is in
  # flight. It exits by itself when the session disappears, which is also the signal that
  # this attempt is over.
  bash "$HERE/_fetch_artifacts.sh" "$SESSION" >> "$LOG" 2>&1 &
  fetcher=$!

  marker="$(wc -l < "$LOG" 2>/dev/null || echo 0)"
  bash "$HERE/launch.sh" 2>&1 | tee -a "$LOG"
  status="${PIPESTATUS[0]}"

  # Being refused a GPU is not the same as making no progress with one. Free-tier quota
  # runs out and capacity comes and goes, so an attempt that never got a machine should
  # wait longer and try again rather than count against the stall budget, which exists to
  # stop a session that is dying mid-stage from looping forever.
  refused=0
  if tail -n +"$((marker + 1))" "$LOG" 2>/dev/null \
     | grep -qiE "Service Unavailable|TooManyAssignments|quota|ResourceExhausted|no backend"; then
    refused=1
  fi

  kill "$fetcher" 2>/dev/null
  wait "$fetcher" 2>/dev/null

  after="$(artifact_bytes)"
  gained=$(( after - before ))
  echo "=== attempt $attempt exited $status; rescued $gained new bytes" | tee -a "$LOG"

  case "$status" in
    0)
      echo "=== pipeline finished" | tee -a "$LOG"
      exit 0
      ;;
    9)
      # A traceback from the pipeline itself. Retrying cannot fix it, and doing so would
      # bury the error under a dozen identical attempts. Every other nonzero status is
      # infrastructure -- a dropped websocket, a reclaimed VM -- and is retried.
      echo "=== pipeline reported a failure; not retrying (see the traceback above)" \
        | tee -a "$LOG"
      exit 1
      ;;
    *)
      if (( refused == 1 )); then
        # Back off: 10 minutes, then 20, then 30, capped there. Availability returns.
        backoff=$(( 600 * (refused_count + 1) ))
        (( backoff > 1800 )) && backoff=1800
        refused_count=$(( refused_count + 1 ))
        echo "=== no GPU was allocated (attempt $attempt). Free-tier capacity or quota." \
          | tee -a "$LOG"
        echo "=== waiting ${backoff}s before trying again; nothing is lost, every stage" \
          | tee -a "$LOG"
        echo "    resumes from train/artifacts/" | tee -a "$LOG"
        sleep "$backoff"
        continue
      fi
      refused_count=0
      if (( gained > 0 )); then
        stalled=0
      else
        stalled=$(( stalled + 1 ))
        echo "=== no progress on this attempt (stalled=$stalled)" | tee -a "$LOG"
        if (( stalled >= 2 )); then
          echo "=== two consecutive attempts made no progress; stopping" | tee -a "$LOG"
          echo "    Either the session is being reclaimed before the first stage can" \
            | tee -a "$LOG"
          echo "    finish, or free-tier GPU quota is exhausted. A paid runtime is the" \
            | tee -a "$LOG"
          echo "    fix; the pipeline itself will resume from what is in train/artifacts." \
            | tee -a "$LOG"
          exit 3
        fi
      fi
      echo "=== cooling down ${COOLDOWN}s before the next attempt" | tee -a "$LOG"
      sleep "$COOLDOWN"
      ;;
  esac
done

echo "=== exhausted $ATTEMPTS attempts without finishing" | tee -a "$LOG"
exit 4
