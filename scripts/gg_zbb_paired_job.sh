#!/usr/bin/env bash
# One Zbb chunk, generated once and reconstructed with both cards.
set -euo pipefail
(( $# == 4 )) || { echo 'usage: gg_zbb_paired_job.sh RUNTIME MODEL SEED EVENTS' >&2; exit 2; }
repo=${GG_PAIRED_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
runtime=$1 model=$2 seed=$3 events=$4
base=$PWD
scenario=${GG_PAIRED_SAMPLE:-inclusive}
extras=()
score_options=()
case $scenario in
  inclusive) ;;
  bd_kst_k0pi0_gamma) extras=(common.hepmc.weights.csv common.hepmc.summary.json); score_options=(--radiative-kst) ;;
  *) echo "unknown GG_PAIRED_SAMPLE=$scenario" >&2; exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export LB_FLAVTAG_MODEL_DIR="$runtime"
(
  unset KEY4HEP_STACK
  set +u
  source /cvmfs/sw.hsf.org/spackages7/key4hep-stack/2023-04-08/x86_64-centos7-gcc11.2.0-opt/urwcv/setup.sh
  set -u
  export LD_LIBRARY_PATH="$runtime:$PYTHIA8/lib:${LD_LIBRARY_PATH:-}"
  # ROOT discovers these sidecars next to libDelphes.so; libraries alone cannot
  # load HepMCEvent on a host without the original build tree.
  sha256sum "$runtime"/gg_* "$runtime"/lib*.so "$runtime"/*_rdict.pcm "$runtime"/*.tcl \
    "$runtime"/pythia.cmd "$runtime"/fccee_flavtagging_edm4hep_wc_v1.{json,onnx} > inputs.sha256
  if [[ $scenario == inclusive ]]; then
    "$runtime/gg_write_pythia_hepmc" "$runtime/pythia.cmd" "$seed" "$events" common.hepmc
  else
    sha256sum "$runtime"/{evt.pdl,DECAY.DEC,Bd2KstGammaK0Pi0.dec} >> inputs.sha256
    "$runtime/gg_write_radiative_hepmc" "$runtime/pythia.cmd" "$seed" "$events" common.hepmc \
      "$runtime/evt.pdl" "$runtime/DECAY.DEC" "$runtime/Bd2KstGammaK0Pi0.dec"
    for path in "${extras[@]}"; do test -s "$path"; done
  fi
  sha256sum common.hepmc >> inputs.sha256
  for arm in idea020 idea010; do
    if "$runtime/gg_delphes_hepmc" "$runtime/$arm.tcl" "$runtime/edm.tcl" "$arm.root" common.hepmc > "$arm.log" 2>&1; then
      :
    else
      status=$?
      printf 'Delphes arm %s exited %s\n' "$arm" "$status" >&2
      tail -c 16000 "$arm.log" | tr '\r' '\n' >&2
      exit "$status"
    fi
    tail -c 300 "$arm.log" | tr '\r' '\n' | tail -3
  done
)
for arm in idea020 idea010; do
  mkdir "reco_$arm"
  (
    cd "reco_$arm"
    STAGE1_INPUT_ENTRY=1 LB_NCPUS=4 \
      LB_STAGE1_MODULE="$repo/analysis/studies/analysis_preselection_b2gammagamma.py" \
      LB_RECO_CONFIG="$repo/config/b2gammagamma_reco_v5_mva.json" \
      bash "$repo/scripts/stage1_v5_job.sh" "gg_zbb_paired_$arm" 0 "$base/$arm.root"
  )
done
p=(env -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH "$repo/myenv/bin/python")
"${p[@]}" "$repo/studies/calo_designs/gg_zbb_paired_score.py" \
  --reference idea020.root reco_idea020/stage1_v5.root --alternative idea010.root reco_idea010/stage1_v5.root \
  --events "$events" --model "$model" --out scored "${score_options[@]}"
"${p[@]}" "$repo/studies/calo_designs/gg_zbb_paired_gate.py" --reference scored/reference.csv \
  --alternative scored/alternative.csv --roster scored/roster.csv --output scored/tight_gate.json
printf 'seed=%s\nevents=%s\nscenario=%s\n' "$seed" "$events" "$scenario" > generated.txt
# Keep the complete scored candidate tables and generated roster, but not the
# bulky intermediates: the common HepMC hash and inputs allow exact replay.
tar -czf paired.tar.gz scored inputs.sha256 generated.txt "${extras[@]}"
