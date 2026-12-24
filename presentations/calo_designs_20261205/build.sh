#!/usr/bin/env bash
# Rebuild figures + summary (studies/calo_designs/signal_designs.py), deck.tex and the PDF.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
[[ ${SKIP_FIGURES:-0} == 1 ]] || "$repo/myenv/run" python -I "$repo/studies/calo_designs/signal_designs.py" --output-dir "$here/figures"
[[ ${SKIP_FIGURES:-0} == 1 ]] || "$repo/myenv/run" python -I "$repo/studies/calo_designs/limit_reach.py" --output-dir "$here/figures"
cd "$here"; python3 make_deck.py
TEX=$(command -v pdflatex || echo /cvmfs/sft.cern.ch/lcg/external/texlive/2025/bin/x86_64-linux/pdflatex)
"$TEX" -interaction=nonstopmode -halt-on-error deck.tex >/dev/null; "$TEX" -interaction=nonstopmode -halt-on-error deck.tex >/dev/null
mv -f deck.pdf calo_designs_20261205.pdf; rm -f deck.{aux,log,nav,out,snm,toc}
echo "$here/calo_designs_20261205.pdf"
