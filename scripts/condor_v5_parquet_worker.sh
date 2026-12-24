#!/usr/bin/env bash
# One Stage-1 ROOT input file -> one candidate-level Parquet shard.
set -euo pipefail

if (( $# != 4 )); then
  echo "Usage: $0 SAMPLE INPUT_PATH SOURCE_ID OUTPUT_EOS_PATH" >&2
  exit 2
fi
sample=$1
input_path=$2
source_id=$3
output_path=$4
repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
work_dir=$(mktemp -d "${TMPDIR:-/tmp}/v5_parquet_${sample}_${source_id}.XXXXXX")
trap 'rm -rf -- "$work_dir"' EXIT
snapshot="$work_dir/features.root"
parquet="$work_dir/${source_id}.parquet"

unset KEY4HEP_STACK
set +u
source "$repo_dir/external/FCCAnalyses/setup.sh"
set -u
python "$repo_dir/studies/reconstruction/extract_v5_chunk_rdf.py" \
  --sample "$sample" --input "$input_path" --snapshot "$snapshot" --workers 4

# The project venv includes Awkward, Uproot, Pandas and PyArrow for flattening.
# The worker's active Key4hep stack exports Python 3.10 packages through
# PYTHONPATH, while myenv is Python 3.11. Keep the environments isolated.
env -u PYTHONPATH -u PYTHONHOME -u PYTHONUSERBASE \
  "$repo_dir/myenv/bin/python" \
  "$repo_dir/studies/reconstruction/flatten_v5_snapshot_to_parquet.py" \
  --snapshot "$snapshot" --sample "$sample" --source-file "$input_path" \
  --output "$parquet"

EOS_MGM_URL=root://eoslhcb.cern.ch eos mkdir -p "$(dirname "$output_path")"
xrdcp -f "$parquet" "root://eoslhcb.cern.ch//${output_path#/}"
xrdcp -f "${parquet%.parquet}.json" "root://eoslhcb.cern.ch//${output_path%.parquet}.json"
echo "Wrote $output_path"
