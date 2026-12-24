#!/usr/bin/env bash
# Run the rootfit_mh Lb2LGamma macro (unchanged physics) as many parallel toy jobs
# with FCC-ee inputs derived by fccee_v5_shapes/derive_fit_inputs.py.
#
# Usage: run_fccee_toys.sh INPUT_DIR OUT_DIR NJOBS NTOYS_PER_JOB [PARALLEL]
#   INPUT_DIR holds Lb2LG_ForGeneration.input and Lb2LG.input (nData is read from
#   the header line written by derive_fit_inputs.py).
# Each job gets a copy of the macro with only nData, nToys and the random seed
# (1900 + job index) substituted; outputs land in OUT_DIR/job_NNN/ and the
# per-job toy trees are merged into OUT_DIR/toys_merged.root.
# A separate single-toy job (OUT_DIR/plots/) runs the macro's own plotting branch.
set -euo pipefail
in=$(cd "$1" && pwd); out=$2; njobs=$3; ntoys=$4; par=${5:-32}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); src=$(cd "$here/.." && pwd); repo=$(cd "$src/.." && pwd)
ndata=$(grep -m1 -o "nData (S+B, 4700-6500 MeV) = [0-9]*" "$in/Lb2LG_ForGeneration.input" | awk '{print $NF}')
[[ -n $ndata ]] || { echo "nData not found in $in/Lb2LG_ForGeneration.input" >&2; exit 1; }
# hadd merges every job directory it finds, so toys of an earlier run would enter the result.
if compgen -G "$out/job_*" > /dev/null || [[ -e $out/toys_merged.root ]]; then
  echo "$out already holds toys: choose a new output directory" >&2; exit 1
fi
mkdir -p "$out"
prepare() {  # dir seed ntoys
  local d=$1 seed=$2 n=$3
  mkdir -p "$d"
  cp "$src/dGoverdctPSigPdf.h" "$d/dGoverdctPSigPdf.h"
  cp "$src/dGoverdctPSigPdf.cxx" "$d/dGoverdctPSigPdf.cxx"
  cp "$src/Lb2LGamma.C" "$d/Lb2LGamma.C"
  cp "$in/Lb2LG.input" "$in/Lb2LG_ForGeneration.input" "$d/"
  sed -i -e "s/^  Double_t nData = 2000000\. ;/  Double_t nData = ${ndata}. ;/" \
         -e "s/^  Int_t nToys = 1;/  Int_t nToys = ${n};/" \
         -e "s/RooRandom::randomGenerator()->SetSeed(1900) ;/RooRandom::randomGenerator()->SetSeed(${seed}) ;/" "$d/Lb2LGamma.C"
  grep -q "nData = ${ndata}\. ;" "$d/Lb2LGamma.C" && grep -q "nToys = ${n};" "$d/Lb2LGamma.C" \
    && grep -q "SetSeed(${seed})" "$d/Lb2LGamma.C" || { echo "substitution failed in $d" >&2; exit 1; }
}
run_job() {  # dir
  cd "$1"
  unset KEY4HEP_STACK; set +u; source "$repo/external/FCCAnalyses/setup.sh" >/dev/null 2>&1; set -u
  root -l -b -q -e 'gSystem->Load("libRooFit"); gROOT->ProcessLine(".L dGoverdctPSigPdf.cxx+");' \
    -e '.x Lb2LGamma.C' > root.log 2>&1 || { echo "job $1 failed" >&2; tail -5 root.log >&2; return 1; }
  # Keep the generated sample of the single-toy plotting job for comparison plots.
  [[ $(basename "$1") == plots ]] || rm -f Toys_Results.txt
}
export -f run_job; export repo
# Compile the PDF once so parallel jobs do not race on ACLiC.
prepare "$out/plots" 1900 1
for ((j = 0; j < njobs; j++)); do prepare "$(printf '%s/job_%03d' "$out" "$j")" $((1901 + j)) "$ntoys"; done
( cd "$out/plots" && unset KEY4HEP_STACK && set +u && source "$repo/external/FCCAnalyses/setup.sh" >/dev/null 2>&1 && set -u \
  && root -l -b -q -e 'gSystem->Load("libRooFit"); gROOT->ProcessLine(".L dGoverdctPSigPdf.cxx+");' >/dev/null 2>&1 )
for ((j = 0; j < njobs; j++)); do cp "$out/plots"/dGoverdctPSigPdf_cxx* "$(printf '%s/job_%03d' "$out" "$j")/"; done
{ echo "$out/plots"; for ((j = 0; j < njobs; j++)); do printf '%s/job_%03d\n' "$out" "$j"; done; } \
  | xargs -P "$par" -I{} bash -c 'run_job {}'
( unset KEY4HEP_STACK; set +u; source "$repo/external/FCCAnalyses/setup.sh" >/dev/null 2>&1; set -u
  hadd -f "$out/toys_merged.root" "$out"/job_*/Toys_Results.root > /dev/null )
echo "nData=$ndata njobs=$njobs ntoys/job=$ntoys -> $out/toys_merged.root"
