#!/usr/bin/env bash
# Statistics scan of the alpha_gamma sensitivity: same model and fractions as INPUT_DIR,
# nData (= S + B) scaled by each factor; toys run by run_fccee_toys.sh (macro unchanged).
# Usage: run_yield_scan.sh INPUT_DIR OUT_BASE "0.25 0.5 1.5 2" [NJOBS NTOYS]
set -euo pipefail
in=$(cd "$1" && pwd); base=$2; factors=$3; njobs=${4:-32}; ntoys=${5:-2}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
nd=$(grep -m1 -o "nData (S+B, 4700-6500 MeV) = [0-9]*" "$in/Lb2LG_ForGeneration.input" | awk '{print $NF}')
for f in $factors; do
  tag=$(echo "$f" | sed 's/\./p/')
  d="${in}_nscale${tag}"; mkdir -p "$d"
  new=$(python3 -c "print(round($nd*$f))")
  for k in Lb2LG.input Lb2LG_ForGeneration.input; do
    sed "s/nData (S+B, 4700-6500 MeV) = [0-9]*/nData (S+B, 4700-6500 MeV) = $new/; 1a // yield scan: nData scaled by $f from $nd" "$in/$k" > "$d/$k"
  done
  "$here/run_fccee_toys.sh" "$d" "$base/$(basename "$in")_nscale${tag}" "$njobs" "$ntoys" 32 && echo "done nscale $f $(date +%H:%M)"
done
