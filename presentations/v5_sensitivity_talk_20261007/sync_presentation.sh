#!/usr/bin/env bash
# Rebuild the talk, export it into the presentation/ submodule (github.com/qgl90/Fccee_presentation,
# synced to Overleaf), check that it compiles there, and commit + push if anything changed.
# Usage: sync_presentation.sh ["commit message"]   (set REDRAW=1 to regenerate all figures first)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd); dest="$repo/presentation"
msg=${1:-"Update v5 talk from the analysis repository"}
if [[ ${REDRAW:-0} == 1 ]]; then
  for g in bdt selection toys stage1 feeddown; do "$repo/myenv/run" python "$here/plots/fig_$g.py" >/dev/null; done
  for g in bdt selection toys; do "$repo/myenv/run" python "$here/plots/fig_$g.py" --gallery >/dev/null; done
fi
bash "$here/build.sh" >/dev/null
python3 "$here/export_overleaf.py" "$dest"
TEX_BIN=$(command -v pdflatex || echo /cvmfs/sft.cern.ch/lcg/external/texlive/2025/bin/x86_64-linux/pdflatex)
( cd "$dest" && "$TEX_BIN" -interaction=nonstopmode -halt-on-error main.tex >/dev/null && rm -f main.{aux,log,nav,out,snm,toc,pdf} )
cd "$dest"
git add -A
if git diff --cached --quiet; then echo "presentation: no change"; exit 0; fi
git commit -q -m "$msg" -m "Exported by presentations/v5_sensitivity_talk_20261007/sync_presentation.sh."
git push -q origin HEAD:main
echo "pushed $(git rev-parse --short HEAD) to $(git remote get-url origin)"
