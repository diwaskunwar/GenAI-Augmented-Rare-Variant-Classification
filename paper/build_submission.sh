#!/usr/bin/env bash
# Assemble the submission package into paper/submission/. Sources live in raw/; this
# wrapper keeps the documented command short.
exec bash "$(dirname "${BASH_SOURCE[0]}")/raw/build_submission.sh" "$@"
