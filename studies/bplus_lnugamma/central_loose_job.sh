#!/usr/bin/env bash
set -euo pipefail
(( $# == 4 )) || { echo 'usage: central_loose_job.sh REPO SOURCE EVENTS JOB_ID' >&2; exit 2; }
repo=$1 source=$2 events=$3 tag=$4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# Each chunk uses a separate work directory and stages only small derived tables.
env -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH "$repo/myenv/bin/python" \
  "$repo/studies/bplus_lnugamma/central_loose.py" --input "$source" --max-events "$events" --out-dir skim --tag "$tag"
test -s skim/manifest.json
test -s skim/summary.json
tar -czf central_loose.tar.gz -C skim .
