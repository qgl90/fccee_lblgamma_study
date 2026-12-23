#!/usr/bin/env bash
# Run the four radiative Stage 1 chains on <= 1000 events each, for before/after comparisons.
#
#   run_chains.sh CODE_DIR OUT_DIR [CASE ...]
#
# CODE_DIR : checkout (or `git archive` export) whose analysis/, config/ and scripts/ are run
# OUT_DIR  : outputs, one <case>.root and <case>.log per case (keep on EOS or local disk, not AFS)
# Env      : FCCANA_DIR (required when CODE_DIR has no external/FCCAnalyses), NCPUS (1), NEVENTS (1000),
#            JOBS (4 cases at a time), V6=1 (whole-event configs, design from CALO_DESIGN)
# Single-threaded by default: event_entry (rdfentry_), which seeds the frozen per-candidate emulation,
# is not reproducible with implicit multithreading.
set -euo pipefail
(( $# >= 2 )) || { sed -n 2,13p "$0" >&2; exit 2; }
code=$(cd "$1" && pwd); mkdir -p "$2"; out=$(cd "$2" && pwd); shift 2
export NCPUS=${NCPUS:-1} NEVENTS=${NEVENTS:-1000}
(( NEVENTS > 0 && NEVENTS <= 1000 )) || { echo "NEVENTS must be 1..1000" >&2; exit 2; }
C=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee
ZBB=/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zbb_ecm91/events_000083138.root

first() { local f; f=$(compgen -G "$1" | sort | head -1); [[ -n $f ]] || { echo "no input: $1" >&2; return 1; }; echo "$f"; }

run_case() {
  local name=$1 module config input container=""
  case $name in
    lb_signal)   module=analysis_preselection_v5; config=lb_reco_v5_calo_designs_v3
                 input=$(first "$C/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks/Lb2LambdaGammaPhysics_nev1000000_chunk[0-9]_IDEA_edm4hep.root") ;;
    kst_signal)  module=analysis_preselection_bkstgamma; config=bkstgamma_reco_v5_mva_calo_v3
                 input=$(first "$C/calo_designs/studies/bkstgamma_v5_calo_100k/stage0/bd2kstgamma/chunks/*_IDEA_edm4hep.root") ;;
    mumu_signal) module=analysis_preselection_bs2mumugamma; config=bs_reco_v5_mva_calo_v3
                 input=$(first "$C/lblgamma/afs_outputs_moved_20261205/outputs/studies/bs2mumugamma_v5_q2scan_100k/stage0/bs2mumugamma_phsp/chunks/*_IDEA_edm4hep.root") ;;
    phi_*)       module=analysis_preselection_bs2phigamma; config=bs2phigamma_reco_v6 ;;&
    phi_signal)  input=$(first "$C/calo_designs/studies/bs2phigamma_v6_pilot/stage0/bs2phigamma/chunks/*_IDEA_edm4hep.root") ;;
    phi_kst)     input=$(first "$C/calo_designs/studies/bkstgamma_v5_calo_100k/stage0/bd2kstgamma/chunks/*_IDEA_edm4hep.root") ;;
    phi_zbb)     input=$ZBB ;;
    gg_signal)   module=analysis_preselection_b2gammagamma; config=b2gammagamma_reco_v5_mva_calo_v3
                 input=$(first "$C/bsmumugamma/outputs/studies/bs2gammagamma_v5_designs_100k/stage0/bs2gammagamma_phsp/chunks/*_IDEA_edm4hep.root") ;;
    gg_container) module=analysis_preselection_b2gammagamma; config=b2gammagamma_reco_v6_container
                 input=$(first "$C/bsmumugamma/outputs/studies/bs2gammagamma_v5_designs_100k/stage0/bs2gammagamma_phsp/chunks/*_IDEA_edm4hep.root") ;;
    kst_zbb)     module=analysis_preselection_bkstgamma; config=bkstgamma_reco_v5_mva_calo_v3; input=$ZBB ;;
    lb_zbb)      module=analysis_preselection_v5; config=lb_reco_v5_calo_designs_v3; input=$ZBB ;;
    mumu_zbb)    module=analysis_preselection_bs2mumugamma; config=bs_reco_v5_mva_calo_v3; input=$ZBB ;;
    gg_zbb)      module=analysis_preselection_b2gammagamma; config=b2gammagamma_reco_v5_mva_calo_v3; input=$ZBB ;;
    *) echo "unknown case $name" >&2; return 2 ;;
  esac
  # V6=1: whole-event emulation configs; the design comes from CALO_DESIGN (unset = input detector)
  if [[ -n ${V6:-} ]]; then case $name in
    lb_*) config=lb_reco_v6 ;; kst_*) config=bkstgamma_reco_v6 ;; mumu_*) config=bs2mumugamma_reco_v6 ;; gg_*) config=b2gammagamma_reco_v6_calo ;;
  esac; fi
  local host=eoslhcb; [[ $input == /eos/experiment/* ]] && host=eospublic
  local w; w=$(mktemp -d "${TMPDIR:-/tmp}/chain_${name}_XXXX")
  ( cd "$w"
    export LB_NCPUS=$NCPUS LB_RECO_CONFIG=$code/config/$config.json STAGE1_INPUT_ENTRY=1
    export LB_STAGE1_MODULE=$code/analysis/studies/$module.py
    bash "$code/scripts/stage1_v5_job.sh" "$name" "$NEVENTS" "root://$host.cern.ch/$input" ) > "$out/$name.log" 2>&1 \
    && cp "$w/stage1_v5.root" "$out/$name.root" && echo "ok   $name" || { echo "FAIL $name (see $out/$name.log)"; rm -rf "$w"; return 1; }
  rm -rf "$w"
}
export -f run_case first; export code out C ZBB
cases=("$@"); (( ${#cases[@]} )) || cases=(lb_signal kst_signal mumu_signal gg_signal gg_container kst_zbb)
printf '%s\n' "${cases[@]}" | xargs -P "${JOBS:-4}" -I{} bash -c 'set -euo pipefail; run_case {}'
