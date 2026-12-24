#!/usr/bin/env bash
# Condor inherits the submit shell's environment; let produce_chunk.sh set up
# its own Key4hep stack on the execute node instead of seeing the submit host's
# KEY4HEP_STACK marker and refusing to start.
set -euo pipefail

repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
unset KEY4HEP_STACK
exec "$repo_dir/scripts/produce_chunk.sh" "$@"
