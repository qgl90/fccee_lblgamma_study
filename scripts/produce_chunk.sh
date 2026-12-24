#!/usr/bin/env bash
# Produce one independent Pythia8/EvtGen/Delphes EDM4hep chunk.
set -euo pipefail

repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$repo_dir"

usage() {
    cat <<'EOF'
Produce and validate one independent Pythia8/EvtGen/Delphes chunk.

Usage:
  bash scripts/produce_chunk.sh SAMPLE CHUNK SEED CHUNK_EVENTS TOTAL_EVENTS

Samples: Lb2LambdaGamma, Lb2LambdaGammaPhysics,
         Lb2LambdaEta, Lb2LambdaEtaPhysics,
         Lb2LambdaPi0, Lb2LambdaPi0Physics
Outputs: outputs/delphes/chunks/ and outputs/logs/.
Set GEN_SETUP to choose the Key4hep generation setup script.
Generic decays: any SAMPLE name with LB_DECAY_FILE=<.dec>, optionally
LB_SIGNAL_PDG (5122), LB_SIGNAL_ALIAS (Lambdab0_SIGNAL), LB_PYTHIA_CARD,
LB_DELPHES_CARD, LB_EDM4HEP_CARD, LB_OUTPUT_TAG (IDEA) and
LB_DETECTOR_SCENARIO (reference_idea_2t). Output dir: LB_DELPHES_OUTPUT_DIR/chunks.
Scenario names and card/stack combinations are defined in
config/central_configuration.json (generation_scenarios).
EOF
}
if [[ ${1:-} == "--help" || ${1:-} == "-h" ]]; then usage; exit 0; fi
if (( $# != 5 )); then
    usage >&2
    exit 2
fi
sample=$1
chunk=$2
seed=$3
chunk_events=$4
total_events=$5
case "$sample" in
    Lb2LambdaGamma) decay_file=evtgen/Lb2LambdaGamma.dec ;;
    Lb2LambdaGammaPhysics) decay_file=evtgen/Lb2LambdaGamma_trpol.dec ;;
    Lb2LambdaEta) decay_file=evtgen/Lb2LambdaEta.dec ;;
    Lb2LambdaEtaPhysics) decay_file=evtgen/Lb2LambdaEtaPhysics.dec ;;
    Lb2LambdaPi0) decay_file=evtgen/Lb2LambdaPi0PHSP.dec ;;
    Lb2LambdaPi0Physics) decay_file=evtgen/Lb2LambdaPi0.dec ;;
    *) decay_file= ;;
esac
# Generic decay studies: any sample name with an explicit decay file and signal particle.
decay_file=${LB_DECAY_FILE:-$decay_file}
[[ -n "$decay_file" ]] || { echo "Unknown sample $sample: set LB_DECAY_FILE" >&2; exit 2; }
[[ -f "$decay_file" ]] || { echo "Decay file not found: $decay_file" >&2; exit 2; }
signal_pdg=${LB_SIGNAL_PDG:-5122}
signal_alias=${LB_SIGNAL_ALIAS:-Lambdab0_SIGNAL}
pythia_card=${LB_PYTHIA_CARD:-cards/p8_ee_Zbb_ecm91_EVTGEN.cmd}
delphes_card=${LB_DELPHES_CARD:-cards/card_IDEA.tcl}
edm4hep_card=${LB_EDM4HEP_CARD:-cards/edm4hep_IDEA.tcl}
output_tag=${LB_OUTPUT_TAG:-IDEA}
detector_scenario=${LB_DETECTOR_SCENARIO:-unset}
[[ "$output_tag" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "Invalid LB_OUTPUT_TAG: $output_tag" >&2; exit 2; }
for f in "$pythia_card" "$delphes_card" "$edm4hep_card"; do
    [[ -f "$f" ]] || { echo "Card not found: $f" >&2; exit 2; }
done
for value in "$chunk" "$seed" "$chunk_events" "$total_events"; do
    [[ "$value" =~ ^[0-9]+$ ]] || { echo "Arguments must be nonnegative integers" >&2; exit 2; }
done
(( seed > 0 && chunk_events > 0 && total_events > 0 )) || exit 2
[[ -z ${KEY4HEP_STACK:-} ]] || { echo "Run without a sourced Key4hep stack" >&2; exit 2; }

stack=${GEN_SETUP:-/cvmfs/sw.hsf.org/spackages7/key4hep-stack/2023-04-08/x86_64-centos7-gcc11.2.0-opt/urwcv/setup.sh}
stem="${sample}_nev${total_events}_chunk${chunk}"
delphes_out_dir=${LB_DELPHES_OUTPUT_DIR:-outputs/delphes}
production_log_dir=${LB_PRODUCTION_LOG_DIR:-outputs/logs}
output="$delphes_out_dir/chunks/${stem}_${output_tag}_edm4hep.root"
partial="${output}.partial.root"
log="$production_log_dir/${stem}.production.log"
mkdir -p work/cards "$delphes_out_dir/chunks" "$production_log_dir"

# What a chunk was made from: the log must record the same settings, input files (by content) and stack.
header="sample=$sample chunk=$chunk total_events=$total_events chunk_events=$chunk_events seed=$seed"
input_hashes=$(sha256sum "$decay_file" "$pythia_card" "$delphes_card" "$edm4hep_card" | cut -d' ' -f1)
same_provenance() {
    [[ -f "$log" && $(head -n 1 "$log") == "$header" ]] || return 1
    [[ $(sed -n '2,5s/^input=.* sha256=//p' "$log") == "$input_hashes" ]] || return 1
    sed -n 6p "$log" | grep -qF "signal_pdg=$signal_pdg signal_alias=$signal_alias stack=$stack host="
}

if [[ -e "$output" ]]; then
    [[ -f "$log" ]] || { echo "Existing chunk has no provenance log: $log" >&2; exit 1; }
    same_provenance || {
        echo "Existing chunk was generated with other settings, input files or stack (or its log does not record them): $output" >&2; exit 1;
    }
    set +u
    source "$stack" >/dev/null 2>&1
    set -u
    python3 scripts/check_root_entries.py "$output" "$chunk_events"
    echo "Existing verified chunk: $output"
    exit 0
fi
if [[ -e "$partial" ]]; then
    same_provenance || {
        echo "Partial chunk has missing or mismatched provenance: $partial" >&2
        exit 1
    }
    set +u
    source "$stack" >/dev/null 2>&1
    set -u
    if python3 scripts/check_root_entries.py "$partial" "$chunk_events"; then
        mv "$partial" "$output"
        echo "Recovered verified chunk: $output"
        exit 0
    fi
    echo "Partial chunk is not complete; inspect or remove it before retrying: $partial" >&2
    exit 1
fi

# One card per attempt: studies that share a sample name must not overwrite each other's seed.
card=$(mktemp "work/cards/${stem}_${output_tag}_XXXXXX.cmd")
trap 'rm -f -- "$card"' EXIT
python3 scripts/prepare_pythia_card.py \
    --input "$pythia_card" \
    --output "$card" --nevents "$chunk_events" --seed "$seed"
echo "$header" > "$log"
for f in "$decay_file" "$pythia_card" "$delphes_card" "$edm4hep_card"; do
    printf 'input=%s sha256=%s\n' "$f" "$(sha256sum "$f" | cut -d' ' -f1)" >> "$log"
done
printf 'signal_pdg=%s signal_alias=%s stack=%s host=%s output_tag=%s detector_scenario=%s\n' \
    "$signal_pdg" "$signal_alias" "$stack" "$(hostname)" "$output_tag" "$detector_scenario" >> "$log"
set +u
source "$stack" >> "$log" 2>&1
set -u
{
    command -v DelphesPythia8EvtGen_EDM4HEP_k4Interface
    DelphesPythia8EvtGen_EDM4HEP_k4Interface \
        "$delphes_card" "$edm4hep_card" \
        "$card" "$partial" \
        evtgen/DECAY.DEC evtgen/evt.pdl \
        "$decay_file" \
        "$signal_pdg" "$signal_alias" 1
    python3 scripts/check_root_entries.py "$partial" "$chunk_events"
} >> "$log" 2>&1
mv "$partial" "$output"
echo "Completed chunk: $output"
