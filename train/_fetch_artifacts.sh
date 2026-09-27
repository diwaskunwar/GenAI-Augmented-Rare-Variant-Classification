#!/usr/bin/env bash
# Pull expensive interim artefacts off the VM as soon as they exist.
#
# Free Colab reclaims VMs without warning and takes the local disk with them. Feature
# extraction is the costly stage, so each finished feature file is copied to the laptop
# the moment it appears; a later session can re-upload and skip recomputing it.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SESSION="${1:-grid2}"
DEST="$HERE/artifacts"
mkdir -p "$DEST"

# Ordered by cost of recomputation. features_vus.npz is the largest single stage in the
# pipeline (tens of thousands of variants), so losing it hurts most.
want=(features_train.npz features_test.npz
      features_syn_neighbour_1x.npz features_syn_threshold_1x.npz
      features_syn_neighbour_1x_filtered.npz features_syn_threshold_1x_filtered.npz
      features_vus.npz
      features_syn_neighbour_5x.npz features_syn_threshold_5x.npz
      # The generated variant tables cost as much GPU time as the feature files that
      # follow them, and a session reclaimed between the two stages would otherwise
      # discard the generation and repeat it.
      synthetic_neighbour_1x.parquet synthetic_threshold_1x.parquet
      synthetic_neighbour_1x_filtered.parquet synthetic_threshold_1x_filtered.parquet
      synthetic_neighbour_5x.parquet synthetic_threshold_5x.parquet)

# Checkpoints are different from finished artefacts: they are large, they change
# constantly, and they are only worth having if the session dies mid-stage -- which is
# exactly when you cannot plan for it. So they are refetched on a slow cycle rather than
# every poll, overwriting the previous copy. A reclaimed session then costs the work since
# the last rescue instead of the whole stage. Losing a 30-minute feature extraction at
# protein 600 of 1,511 is what prompted this.
checkpoints=(features_syn_neighbour_1x.checkpoint.npz
             features_syn_threshold_1x.checkpoint.npz
             features_vus.checkpoint.npz
             synthetic_neighbour_1x.checkpoint.parquet
             synthetic_threshold_1x.checkpoint.parquet)
CHECKPOINT_EVERY="${CHECKPOINT_EVERY:-5}"   # in poll cycles
cycle=0

while true; do
  cycle=$((cycle + 1))
  if (( cycle % CHECKPOINT_EVERY == 0 )); then
    listing="$( (cd "$HERE" && uv run colab ls -s "$SESSION" /content/code/data/interim 2>/dev/null) )"
    for f in "${checkpoints[@]}"; do
      printf '%s' "$listing" | grep -q "$f" || continue
      echo "$(date +%H:%M:%S) refreshing checkpoint $f"
      (cd "$HERE" && uv run colab download -s "$SESSION" \
        "/content/code/data/interim/$f" "$DEST/$f.part" >/dev/null 2>&1) \
        && mv "$DEST/$f.part" "$DEST/$f" \
        && echo "  saved $f ($(du -h "$DEST/$f" | cut -f1))"
    done
  fi
  for f in "${want[@]}"; do
    [[ -f "$DEST/$f" ]] && continue
    if (cd "$HERE" && uv run colab ls -s "$SESSION" /content/code/data/interim 2>/dev/null) | grep -q "$f"; then
      echo "$(date +%H:%M:%S) fetching $f"
      (cd "$HERE" && uv run colab download -s "$SESSION" "/content/code/data/interim/$f" "$DEST/$f") \
        && echo "  saved $DEST/$f ($(du -h "$DEST/$f" | cut -f1))" \
        && rm -f "$DEST/${f%.npz}.checkpoint.npz" "$DEST/${f%.parquet}.checkpoint.parquet"
    fi
  done
  if (cd "$HERE" && uv run colab sessions 2>/dev/null | grep -q "\[$SESSION\]"); then :; else
    echo "session $SESSION gone; stopping fetcher"; exit 0
  fi
  sleep 120
done
