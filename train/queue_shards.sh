#!/usr/bin/env bash
# Push shards as GPU slots free up, on whichever account has one.
#
#   bash train/queue_shards.sh threshold_20x 8 "3 7" "sejaldahal amisisha sejal098"
#
# Kaggle allows two concurrent GPU sessions per account and refuses the third outright --
# "Maximum batch GPU session count of 2 reached" is a push error, not a queue, so shards
# fired off together are simply dropped.
#
# An earlier version pinned each shard to one account and waited for it. That left a
# third account's slot idle while the queue blocked on a busy one. This tries every
# account in the pool each round, so a shard goes wherever a slot opens first.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARM="${1:?arm}"; SHARDS="${2:?shard count}"
PENDING="${3:?shard numbers}"; POOL="${4:?account names}"

remaining=($PENDING)
for round in $(seq 1 240); do
  (( ${#remaining[@]} )) || break
  still=()
  for shard in "${remaining[@]}"; do
    placed=0
    for acct in $POOL; do
      out=$(ACCOUNT="$acct" ARM="$ARM" SHARD="$shard" SHARDS="$SHARDS" \
            bash "$HERE/kaggle_650m_arms_launch.sh" --push 2>&1)
      if grep -q 'successfully pushed' <<<"$out"; then
        echo "    shard $shard -> $acct at $(date '+%H:%M')"
        placed=1; break
      fi
      grep -q 'Maximum batch GPU session count' <<<"$out" && continue
      echo "    shard $shard refused by $acct:" >&2
      grep -iE 'error|forbidden|denied' <<<"$out" | head -1 >&2
    done
    (( placed )) || still+=("$shard")
  done
  remaining=("${still[@]:-}")
  remaining=($(printf '%s\n' "${remaining[@]}" | grep -v '^$' || true))
  (( ${#remaining[@]} )) && { echo "    ${#remaining[@]} still waiting; retrying in 60s"; sleep 60; }
done
echo "queue drained at $(date '+%H:%M')"
