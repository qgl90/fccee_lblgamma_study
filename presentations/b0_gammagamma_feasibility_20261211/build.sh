#!/usr/bin/env bash
# Author: Renato Quagliani (rquaglia@cern.ch)
set -euo pipefail
cd "$(dirname "$0")"
if command -v pdflatex >/dev/null 2>&1; then
  TEX_BIN=$(command -v pdflatex)
elif [[ -x /cvmfs/sft.cern.ch/lcg/external/texlive/2025/bin/x86_64-linux/pdflatex ]]; then
  TEX_BIN=/cvmfs/sft.cern.ch/lcg/external/texlive/2025/bin/x86_64-linux/pdflatex
else
  echo "pdflatex is required to compile this Beamer deck" >&2
  exit 2
fi
for _ in 1 2; do
  "$TEX_BIN" -interaction=nonstopmode -halt-on-error b0_gammagamma_feasibility_20261211.tex >/dev/null
done
echo "$(pwd)/b0_gammagamma_feasibility_20261211.pdf"
