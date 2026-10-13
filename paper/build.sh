#!/usr/bin/env bash
# Build the manuscript. Sources live in raw/; this wrapper exists so the command
# documented across the repository, `bash paper/build.sh`, keeps working.
exec bash "$(dirname "${BASH_SOURCE[0]}")/raw/build.sh" "$@"
