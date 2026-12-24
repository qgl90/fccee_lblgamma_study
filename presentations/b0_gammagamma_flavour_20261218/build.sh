#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
TEX_BIN=${TEX_BIN:-/cvmfs/sft.cern.ch/lcg/external/texlive/2025/bin/x86_64-linux/pdflatex}
for _ in 1 2; do "$TEX_BIN" -interaction=nonstopmode -halt-on-error b0_gammagamma_flavour_20261218.tex >/dev/null; done
echo "$(pwd)/b0_gammagamma_flavour_20261218.pdf"
