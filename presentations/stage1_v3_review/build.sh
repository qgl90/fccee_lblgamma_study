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
"$TEX_BIN" -interaction=nonstopmode -halt-on-error stage1_v3_review.tex >/dev/null
"$TEX_BIN" -interaction=nonstopmode -halt-on-error stage1_v3_review.tex >/dev/null
echo "$(pwd)/stage1_v3_review.pdf"
