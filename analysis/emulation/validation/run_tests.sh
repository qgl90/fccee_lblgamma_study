#!/usr/bin/env bash
# Emulation tests in the FCCAnalyses environment:  run_tests.sh [EDM4HEP_FILE]
set -eo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); repo=$(cd "$here/../../.." && pwd)
unset KEY4HEP_STACK
source "${FCCANA_DIR:-$repo/external/FCCAnalyses}/setup.sh" >/dev/null
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$repo/analysis/studies:$PYTHONPATH"
python3 "$here/test_engine.py" ${1:+--input "$1"}
