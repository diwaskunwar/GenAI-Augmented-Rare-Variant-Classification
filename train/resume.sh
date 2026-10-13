#!/usr/bin/env bash
# Continue a kernel that ran out of session time.
#
#   bash train/resume.sh ratio_replicates
#
# Kaggle gives a kernel one session; a job longer than that cannot simply be relaunched,
# because /kaggle/working starts empty and the run would recompute from the beginning.
# The artefacts it did finish are in its output, so the loop is: fetch what completed,
# send it back up as dataset input, and push the same stage again. run.py skips any step
# whose output is already present and complete, so the new session starts where the old
# one stopped.
#
# This does not reduce the GPU-hours a job costs. It is what makes a job longer than one
# session possible at all, and it is why the twentyfold ratio arm is reachable despite
# exceeding a single session on its own.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE="$(cd "$HERE/.." && pwd)/code"
cd "$HERE"

STAGE="${1:?usage: resume.sh <stage>   e.g. ratio_replicates}"

echo "==> retrieving whatever the last session finished"
bash kaggle_extras_launch.sh --fetch

echo "==> what is now on disk for this stage"
ls -1 "$CODE"/data/interim/esm150m/features_syn_*.npz 2>/dev/null |
  xargs -n1 basename 2>/dev/null | sed 's/^/    /' || echo "    (no synthetic arms yet)"

echo "==> sending it back up and pushing $STAGE again"
STAGE_SYN=1 STAGES="$STAGE" bash kaggle_extras_launch.sh --push

cat <<'NOTE'

The new session will print "reusing <file>" for each step it skips. If it instead
recomputes something you expected it to skip, the artefact came back truncated: run.py
opens each file and checks its row count rather than trusting that it exists, so a
half-written file from a killed session is recomputed rather than trained on.
NOTE
