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
#      FCCANA_BZ (tesla, read by the field-aware build only; unset = 2 T),
#      STAGE1_BDT_FILTER (unset = none; "mode": studies/mva/stage1_bdt_filter.py with STAGE1_BDT_MODEL_DIR;
#        "lb_v5": the frozen Lb v5 Stage 2 filter, label <sample>_rescored so v5_bdt_split = -1: the v5
#        train/test membership of central files is recovered offline from the v5 Stage 2 outputs), STAGE1_BDT_CUT: soft storage cut. The filtered file
#        replaces ./stage1_v5.root (the unfiltered one is not kept) and its sidecar is ./stage1_v5.root.bdt.json.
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

# Optional soft BDT (storage) cut in the same job, run in the repo's ROOT 6.36 environment.
if [[ -n ${STAGE1_BDT_FILTER:-} ]]; then
  clean=(env -u PYTHONPATH -u PYTHONHOME -u ROOTSYS -u LD_LIBRARY_PATH -u KEY4HEP_STACK -u ROOT_INCLUDE_PATH)
  mv stage1_v5.root stage1_unfiltered.root
  # copy the model to the job directory: ROOT 6.36 can segfault reading through the EOS FUSE mount
  source "$repo/scripts/eos_endpoint.sh"
  fetch_model() {  # fetch_model SRC_DIR FILE...
    local src=$1; shift; mkdir -p bdt_model
    for f in "$@"; do
      if [[ $src == /eos/* && -n $(command -v xrdcp) ]]; then xrdcp -s -f "$(eos_server "$src")/$src/$f" "bdt_model/$f"
      else cp -f "$src/$f" "bdt_model/$f"; fi
    done
  }
  case $STAGE1_BDT_FILTER in
    mode)
      fetch_model "$STAGE1_BDT_MODEL_DIR" model.json training_summary.json
      "${clean[@]}" "$repo/myenv/run" python -u "$repo/studies/mva/stage1_bdt_filter.py" \
        --input stage1_unfiltered.root --model-dir bdt_model --cut "$STAGE1_BDT_CUT" \
        --output stage1_v5.root ;;
    lb_v5)
      fetch_model "${STAGE1_BDT_MODEL_DIR:-/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007/model}" \
        v5_weighted_bdt_rbdt.root training_summary.json
      md=bdt_model
      "${clean[@]}" "$repo/myenv/run" python -u "$repo/studies/reconstruction/stage2_v5_filter.py" \
        --input stage1_unfiltered.root --source-file "${V5_STAGE2_SPLIT_SOURCE:-stage1_unfiltered.root}" \
        --sample "${sample}_rescored" --model "$md/v5_weighted_bdt_rbdt.root" \
        --features-json "$repo/studies/reconstruction/v5_bdt_feature_schema.json.in" \
        --training-summary "$md/training_summary.json" --score-cut "$STAGE1_BDT_CUT" --filter \
        --output stage1_v5.root
      mv stage1_v5.root.stage2.json stage1_v5.root.bdt.json ;;
    *) echo "unknown STAGE1_BDT_FILTER=$STAGE1_BDT_FILTER" >&2; exit 2 ;;
  esac
  rm -rf stage1_unfiltered.root bdt_model
  test -s stage1_v5.root && test -s stage1_v5.root.bdt.json
fi
