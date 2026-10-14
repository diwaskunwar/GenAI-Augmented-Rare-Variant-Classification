#!/usr/bin/env bash
# Push shards as GPU slots free up.
#
#   bash train/queue_shards.sh threshold_20x 8 "3:sejaldahal 4:amisisha 7:amisisha"
#
# Kaggle allows two concurrent GPU sessions per account and refuses the third with
# "Maximum batch GPU session count of 2 reached" -- a push error, not a queue. Four of
# eight shards were rejected that way. This waits for a slot on the named account and
# pushes then, so the whole arm lands without anyone watching for openings.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARM="${1:?arm}"; SHARDS="${2:?shard count}"; PENDING="${3:?list of shard:account}"

for item in $PENDING; do
  shard="${item%%:*}"; acct="${item#*:}"
  echo "==> waiting for a slot on $acct to push shard $shard"
  for attempt in $(seq 1 240); do          # up to four hours per shard
    out=$(ACCOUNT="$acct" ARM="$ARM" SHARD="$shard" SHARDS="$SHARDS" \
          bash "$HERE/kaggle_650m_arms_launch.sh" --push 2>&1)
    if grep -q 'successfully pushed' <<<"$out"; then
      echo "    shard $shard pushed to $acct at $(date '+%H:%M')"
      break
    fi
    if grep -q 'Maximum batch GPU session count' <<<"$out"; then
      sleep 60; continue
    fi
    # Anything else is a real failure: report it rather than retry for four hours.
    echo "    shard $shard failed on $acct:" >&2
    grep -iE 'error|forbidden|denied' <<<"$out" | head -2 >&2
    break
  done
done
echo "queue drained at $(date '+%H:%M')"
