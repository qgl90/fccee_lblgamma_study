#!/usr/bin/env bash
# One v5 Stage-1 ROOT file -> one Stage-2 BDT-filtered ROOT file (+ .stage2.json).
# Usage: condor_v5_stage2_worker.sh SAMPLE_DIR SAMPLE_LABEL INPUT OUTPUT
# OUTPUT under /eos is copied with xrdcp; any other path is a plain local copy.
set -euo pipefail
if (( $# != 4 )); then echo "Usage: $0 SAMPLE_DIR SAMPLE_LABEL INPUT OUTPUT" >&2; exit 2; fi
sample_dir=$1; label=$2; input=$3; output=$4
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$repo/scripts/eos_endpoint.sh"
model_dir=${V5_STAGE2_MODEL_DIR:-/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007/model}
score_cut=${V5_STAGE2_SCORE_CUT:-0.4}
work=$(mktemp -d "${TMPDIR:-/tmp}/v5_stage2_${sample_dir}.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
cd "$work"   # GenerateDictionary writes its files into the working directory
local_out="$work/$(basename "$output")"
# ROOT 6.36 can segfault when opening Stage-1 files through the EOS FUSE path.
# Read input and model through XRootD into worker-local scratch instead. Keep
# the original EOS input string separately because it is part of the training
# split key (sample, source_file, event_entry).
to_xrootd() {
  case "$1" in
    root://*) printf '%s\n' "$1" ;;
    /eos/*) printf '%s//%s\n' "$(eos_server "$1")" "${1#/}" ;;
    *) printf '%s\n' "$1" ;;
  esac
}
# fetch SRC DEST: xrdcp for EOS/XRootD sources when available, plain cp otherwise
# (local/AFS files, or EOS through the FUSE mount on hosts without xrdcp).
fetch() {
  if [[ $1 == root://* || ( $1 == /eos/* && -n $(command -v xrdcp) ) ]]; then
    xrdcp -f "$(to_xrootd "$1")" "$2"
  else
    cp -f "$1" "$2"
  fi
}
fetch "$input" "$work/stage1.root"
fetch "$model_dir/v5_weighted_bdt_rbdt.root" "$work/v5_weighted_bdt_rbdt.root"
fetch "$model_dir/training_summary.json" "$work/training_summary.json"

# Keep the submitting shell's Key4hep Python environment out of the ROOT 6.36 job.
env -u PYTHONPATH -u PYTHONHOME -u ROOTSYS -u LD_LIBRARY_PATH -u KEY4HEP_STACK \
  "$repo/myenv/run" python -u "$repo/studies/reconstruction/stage2_v5_filter.py" \
  --input "$work/stage1.root" --source-file "${V5_STAGE2_SPLIT_SOURCE:-$input}" --sample "$label" \
  --model "$work/v5_weighted_bdt_rbdt.root" \
  --features-json "$repo/studies/reconstruction/v5_bdt_feature_schema.json.in" \
  --training-summary "$work/training_summary.json" \
  --score-cut "$score_cut" --filter --output "$local_out"
if [[ $output == /eos/* && -n $(command -v xrdcp) ]]; then
  server=$(eos_server "$output")
  EOS_MGM_URL=$server eos mkdir -p "$(dirname "$output")"
  xrdcp -f "$local_out" "$server//${output#/}"
  xrdcp -f "$local_out.stage2.json" "$server//${output#/}.stage2.json"
else
  mkdir -p "$(dirname "$output")"; cp -f "$local_out" "$local_out.stage2.json" "$(dirname "$output")/"
fi
echo "Wrote $output"
