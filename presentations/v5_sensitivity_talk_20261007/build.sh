#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 make_talk.py
TEX_BIN=$(command -v pdflatex || echo /cvmfs/sft.cern.ch/lcg/external/texlive/2025/bin/x86_64-linux/pdflatex)
"$TEX_BIN" -interaction=nonstopmode -halt-on-error talk.tex >/dev/null
"$TEX_BIN" -interaction=nonstopmode -halt-on-error talk.tex >/dev/null
mv -f talk.pdf v5_sensitivity_talk_20261007.pdf
echo "$(pwd)/v5_sensitivity_talk_20261007.pdf"
