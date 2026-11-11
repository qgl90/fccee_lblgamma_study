#!/usr/bin/env bash
# Run one v5 Stage-1 input chunk and copy its tuple to the requested EOS path.
set -euo pipefail

if (( $# != 5 )); then
  echo "Usage: $0 SAMPLE CHUNK INPUT_URL OUTPUT_DIR OUTPUT_URL" >&2
  exit 2
fi
sample=$1
chunk=$2
input_url=$3
output_dir=$4
output_url=$5
repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
work_dir=$(mktemp -d "${TMPDIR:-/tmp}/stage1_v5_${sample}_${chunk}.XXXXXX")
trap 'rm -rf -- "$work_dir"' EXIT
cd "$work_dir"

unset KEY4HEP_STACK
set +u
source "$repo_dir/external/FCCAnalyses/setup.sh"
set -u

analysis_args=(
  run
  "$repo_dir/analysis/studies/analysis_preselection_v5.py"
  --batch
  --output stage1_v5_chunk.root
  --ncpus 4
  --sample-name "$sample"
  --input-glob "$input_url"
  --chunks 1
  --comp-group
  group_u_FCC.local_gen
  --queue
  workday
  --output-eos
  "$output_dir"
  --eos-type
  eoslhcb
  --files-list
  "$input_url"
)

# Optional bounded trial for a manual smoke test. Keep its EOS destination
# separate from production; omit this variable for the full input chunk.
if [[ -n ${LB_STAGE1_TEST_EVENTS:-} ]]; then
  [[ "$LB_STAGE1_TEST_EVENTS" =~ ^[1-9][0-9]*$ ]] || {
    echo "LB_STAGE1_TEST_EVENTS must be a positive integer" >&2
    exit 2
  }
  analysis_args+=(--nevents "$LB_STAGE1_TEST_EVENTS")
fi

"$repo_dir/external/FCCAnalyses/bin/fccanalysis" "${analysis_args[@]}"

test -s stage1_v5_chunk.root
xrdcp -f stage1_v5_chunk.root "$output_url"
