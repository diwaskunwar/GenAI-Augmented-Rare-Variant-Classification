#!/usr/bin/env bash
# Pick one Kaggle account out of train/.env by username, without editing the file.
#
#   eval "$(bash train/kaggle_account.sh witcherrr)"   # exports KAGGLE_KEY/USERNAME
#   bash train/kaggle_account.sh --list                # show usernames, never tokens
#
# train/.env holds several accounts, each as a KAGGLE_API_TOKEN/KAGGLE_USERNAME pair
# under a comment naming whose it is. Sourcing that file does not select an account: the
# shell applies every assignment in order and the LAST uncommented pair silently wins.
# That cost a run already -- a kernel was pushed under one account and then queried under
# another, which returns "Permission denied" and reads like a bad slug.
#
# This reads the pairs as pairs and selects by username, so the choice is explicit at the
# call site and does not depend on which line happens to be last or commented.
set -euo pipefail

ENV_FILE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/.env"
[[ -f "$ENV_FILE" ]] || { echo "train/.env is missing" >&2; exit 1; }

# Walk uncommented assignments, pairing each token with the username that follows it.
# Tokens are never printed except into the eval'd export for the account asked for.
# bash 3.2 ships on macOS and has no mapfile, so the array is filled by hand.
PAIRS=()
while IFS= read -r line; do PAIRS+=("$line"); done < <(awk -F= '
  /^[[:space:]]*#/      { next }
  /^KAGGLE_API_TOKEN=/  { tok = substr($0, index($0, "=") + 1); next }
  /^KAGGLE_USERNAME=/   { usr = substr($0, index($0, "=") + 1);
                          if (tok != "") { print usr "\t" tok; tok = "" } }
' "$ENV_FILE")

(( ${#PAIRS[@]} > 0 )) || { echo "no complete account pair found in train/.env" >&2; exit 1; }

if [[ "${1:-}" == "--list" || $# -eq 0 ]]; then
  echo "accounts available in train/.env:" >&2
  for p in "${PAIRS[@]}"; do echo "  ${p%%$'\t'*}" >&2; done
  [[ "${1:-}" == "--list" ]] && exit 0
  echo "name one: bash train/kaggle_account.sh <username>" >&2
  exit 1
fi

want="$1"
for p in "${PAIRS[@]}"; do
  usr="${p%%$'\t'*}"; tok="${p#*$'\t'}"
  if [[ "$usr" == "$want" ]]; then
    printf 'export KAGGLE_USERNAME=%q\nexport KAGGLE_KEY=%q\nexport KAGGLE_API_TOKEN=%q\n' \
      "$usr" "$tok" "$tok"
    exit 0
  fi
done

echo "no account named '$want' in train/.env; available:" >&2
for p in "${PAIRS[@]}"; do echo "  ${p%%$'\t'*}" >&2; done
exit 1
