#!/usr/bin/env bash
# One Stage-1 v5 sub-job: run the v5 FCCAnalyses module in-process over the
# given EDM4hep files and write ./stage1_v5.root in the current directory.
# Used by scripts/fccstudy.py through lxhtc (local and Condor alike).
#
#   stage1_v5_job.sh SAMPLE NEVENTS FILE [FILE ...]     (NEVENTS 0 = all)
#
# Env: LB_NCPUS (4), LB_RECO_CONFIG (config/lb_reco_v5_training.json),
#      LB_STAGE1_MODULE (analysis/studies/analysis_preselection_v5.py),
#      FCCANA_DIR (external/FCCAnalyses; a field-aware build for non-2 T scenarios),
#      FCCANA_BZ (tesla, read by the field-aware build only; unset = 2 T)
set -euo pipefail
(( $# >= 3 )) || { sed -n 2,10p "$0" >&2; exit 2; }
sample=$1; nevents=$2; shift 2
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
module=${LB_STAGE1_MODULE:-$repo/analysis/studies/analysis_preselection_v5.py}
export LB_RECO_CONFIG=${LB_RECO_CONFIG:-$repo/config/lb_reco_v5_training.json}

unset KEY4HEP_STACK
set +u
fccana=${FCCANA_DIR:-$repo/external/FCCAnalyses}
source "$fccana/setup.sh"
set -u

args=(run "$module" --batch --output stage1_v5.root --ncpus "${LB_NCPUS:-4}"
      --sample-name "$sample" --input-glob "$1" --chunks 1
      # the v5 module insists on a stage1_v5 EOS tag even for in-process runs; nothing is written there
      --output-eos "$PWD/unused_stage1_v5_eos_tag" --eos-type eoslhcb
      --files-list "$@")
if (( nevents > 0 )); then args+=(--nevents "$nevents"); fi
echo "[stage1_v5_job] fccanalysis ${args[*]}"
echo "[stage1_v5_job] FCCAnalyses $fccana, FCCANA_BZ=${FCCANA_BZ:-unset}"
"$fccana/bin/fccanalysis" "${args[@]}"
test -s stage1_v5.root
