#!/usr/bin/env bash
# Build gg_write_radiative_hepmc against the local generation stack.
#
#   build_gg_write_radiative_hepmc.sh [OUTPUT]
#
# The stack is the one already used for generation
# (/localdisk2/rquaglia/fcc_stacks/setup_delphes_pr226.sh, override with
# GEN_SETUP); the executable is linked against that stack's Pythia 8, EvtGen,
# HepMC3, Photos and Tauola, so run it in the same environment.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
src=$here/gg_write_radiative_hepmc.cc
out=${1:-$here/gg_write_radiative_hepmc}

set +u
# shellcheck disable=SC1090
source "${GEN_SETUP:-/localdisk2/rquaglia/fcc_stacks/setup_delphes_pr226.sh}" >/dev/null
set -u
[[ -n ${PYTHIA8:-} && -n ${EVTGEN:-} ]] ||
    { echo 'PYTHIA8/EVTGEN are not set by the generation stack' >&2; exit 1; }
evtgen_prefix=$(dirname "$EVTGEN")

dependency_prefix() {
    local name=$1 found
    found=$(printf '%s\n' "${CMAKE_PREFIX_PATH:-}" | tr ':' '\n' | grep -m1 "/$name/" || true)
    [[ -n $found ]] || { echo "cannot locate $name in CMAKE_PREFIX_PATH" >&2; exit 1; }
    printf '%s\n' "$found"
}
hepmc3_prefix=$(dependency_prefix hepmc3)
photos_prefix=$(dependency_prefix photos)
tauola_prefix=$(dependency_prefix tauola)

libs=(-L"$PYTHIA8/lib" -L"$evtgen_prefix/lib64" -L"$hepmc3_prefix/lib64"
      -L"$photos_prefix/lib" -L"$tauola_prefix/lib"
      -lpythia8 -lEvtGen -lEvtGenExternal -lHepMC3 -lHepMC3search
      -lPhotospp -lPhotosppHepMC3
      -lTauolaCxxInterface -lTauolaFortran -lTauolaHepMC3)
rpath="$PYTHIA8/lib:$evtgen_prefix/lib64:$hepmc3_prefix/lib64:$photos_prefix/lib:$tauola_prefix/lib"
patched=$(mktemp -d)
trap 'rm -rf -- "$patched"' EXIT
mkdir "$patched/Pythia8Plugins"
# Pythia 8.306's EvtGen wrapper stores a bookkeeping daughter in the lab
# frame; patch that one line locally, never the shared stack installation.
patch --batch --forward --fuzz=0 --output="$patched/Pythia8Plugins/EvtGen.h" \
    "$PYTHIA8/include/Pythia8Plugins/EvtGen.h" "$here/pythia8306_evtgen_duplicate_frame.patch"

"${CXX:-g++}" -O2 -std=c++17 -Wall -Wextra -o "$out" "$src" \
    -I"$patched" -I"$PYTHIA8/include" -I"$evtgen_prefix/include" -I"$hepmc3_prefix/include" \
    "${libs[@]}" -Wl,-rpath,"$rpath"
echo "built $out"
