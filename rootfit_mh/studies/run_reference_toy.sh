#!/usr/bin/env bash
# Reproduce the rootfit_mh Lb2LGamma toy fit without editing the original code.
#
# The original files in rootfit_mh/ carry a " (1)" suffix, while the macro
# includes "dGoverdctPSigPdf.h" and reads "Lb2LG.input" /
# "Lb2LG_ForGeneration.input". This script copies them under the expected
# names into a fresh work directory, compiles the PDF class with ACLiC, runs
# Lb2LGamma() unchanged, and records checksums of every input and output.
#
# Usage: run_reference_toy.sh [--ndata N] [--out DIR]
#   --ndata N  smoke-test only: replace the macro's nData (2,000,000) in the
#              *work copy*; the deviation is recorded in manifest.txt.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
src=$(cd "$here/.." && pwd)
repo=$(cd "$src/.." && pwd)
ndata=""
out="$here/output/reference_toy"
while (( $# )); do
  case $1 in
    --ndata) ndata=$2; shift 2 ;;
    --out) out=$2; shift 2 ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
  esac
done
rm -rf "$out"; mkdir -p "$out"
cp "$src/dGoverdctPSigPdf (1).h"   "$out/dGoverdctPSigPdf.h"
cp "$src/dGoverdctPSigPdf (1).cxx" "$out/dGoverdctPSigPdf.cxx"
cp "$src/Lb2LGamma (1).C"          "$out/Lb2LGamma.C"
cp "$src/Lb2LG (1).input"          "$out/Lb2LG.input"
cp "$src/Lb2LG_ForGeneration (1).input" "$out/Lb2LG_ForGeneration.input"
if [[ -n $ndata ]]; then
  sed -i "s/^  Double_t nData = 2000000\. ;/  Double_t nData = ${ndata}. ;/" "$out/Lb2LGamma.C"
  grep -q "Double_t nData = ${ndata}\. ;" "$out/Lb2LGamma.C" || { echo "nData substitution failed" >&2; exit 1; }
fi
{
  echo "date: $(date -Is)"
  echo "host: $(hostname)"
  echo "nData override: ${ndata:-none (macro default 2000000)}"
  echo "## original inputs (sha256)"
  (cd "$src" && sha256sum "dGoverdctPSigPdf (1).h" "dGoverdctPSigPdf (1).cxx" "Lb2LGamma (1).C" \
     "Lb2LG (1).input" "Lb2LG_ForGeneration (1).input")
} > "$out/manifest.txt"

unset KEY4HEP_STACK
set +u
source "$repo/external/FCCAnalyses/setup.sh" >/dev/null 2>&1
set -u
echo "root: $(root-config --version)" >> "$out/manifest.txt"
cd "$out"
# Compile the custom PDF, then run the macro interpreted (as written, it relies
# on ROOT's autoloading of RooCrystalBall).
/usr/bin/time -v root -l -b -q -e 'gSystem->Load("libRooFit"); gROOT->ProcessLine(".L dGoverdctPSigPdf.cxx+");' \
  -e '.x Lb2LGamma.C' > root.log 2> time.log || { tail -30 root.log; exit 1; }
grep -E "Elapsed|Maximum resident" time.log >> manifest.txt
echo "## outputs (sha256)" >> manifest.txt
sha256sum Lb2LG_mB.pdf Lb2LG_ctP.pdf Lb2LG_ctP_signalregion.pdf Toys_Results.output \
  Lb2LG_allParamsToFit.txt Lb2LG_allParamsToGenerate.txt >> manifest.txt
gzip -f Toys_Results.txt
echo "Wrote $out"
