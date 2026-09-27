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

while true; do
  for f in "${want[@]}"; do
    [[ -f "$DEST/$f" ]] && continue
    if (cd "$HERE" && uv run colab ls -s "$SESSION" /content/code/data/interim 2>/dev/null) | grep -q "$f"; then
      echo "$(date +%H:%M:%S) fetching $f"
      (cd "$HERE" && uv run colab download -s "$SESSION" "/content/code/data/interim/$f" "$DEST/$f") \
        && echo "  saved $DEST/$f ($(du -h "$DEST/$f" | cut -f1))"
    fi
  done
  if (cd "$HERE" && uv run colab sessions 2>/dev/null | grep -q "\[$SESSION\]"); then :; else
    echo "session $SESSION gone; stopping fetcher"; exit 0
  fi
  sleep 120
done
