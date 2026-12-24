#!/usr/bin/env bash
# One truth-filtered Z->bb chunk: generate in parallel, concatenate retained
# HepMC events, run the frozen IDEA020 Delphes card + Stage 1, and score with
# the frozen all-flavour BDT.  The truth filter is only an event preselector;
# every attempt is counted in filter_summary.json.
set -euo pipefail
(( $# == 6 )) || {
  echo 'usage: gg_zbb_filtered_job.sh RUNTIME MODEL SEED_BASE ATTEMPTS_PER_PROC NPROCS REPO' >&2
  exit 2
}
runtime=$1 model=$2 seed_base=$3 per_proc=$4 nprocs=$5 repo=$6
base=$PWD
job_id=${LXHTC_JOB_ID:-local_${seed_base}}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export LB_FLAVTAG_MODEL_DIR="$runtime"

# Hash the frozen inputs before producing anything.
{
  sha256sum "$repo/studies/calo_designs/gg_write_zbb_filtered_hepmc" \
    "$repo/scripts/gg_zbb_filtered_job.sh" "$repo/studies/calo_designs/gg_zbb_filtered_score.py"
  sha256sum "$runtime"/gg_delphes_hepmc "$runtime"/lib*.so "$runtime"/*_rdict.pcm \
    "$runtime"/idea020.tcl "$runtime"/edm.tcl "$runtime"/pythia.cmd \
    "$runtime"/evt.pdl "$runtime"/DECAY.DEC "$runtime"/fccee_flavtagging_edm4hep_wc_v1.{json,onnx}
  sha256sum "$model"/model.json "$model"/training_summary.json
} > inputs.sha256

pythia_root=/cvmfs/sw.hsf.org/spackages7/pythia8/8.306/x86_64-centos7-gcc11.2.0-opt/dhhih
pids=()
for ((i=0; i<nprocs; ++i)); do
  seed=$((seed_base + i))
  (
    env -i HOME="${HOME:-/tmp}" USER="${USER:-$(id -un)}" PATH="/usr/local/bin:/usr/bin:/bin" \
      LD_LIBRARY_PATH="$runtime:$pythia_root/lib" \
      PYTHIA8DATA="$pythia_root/share/Pythia8/xmldoc" \
      "$repo/studies/calo_designs/gg_write_zbb_filtered_hepmc" \
      "$runtime/pythia.cmd" "$seed" "$per_proc" "part_${i}.hepmc" \
      "$runtime/evt.pdl" "$runtime/DECAY.DEC" > "filter_${i}.log" 2>&1
  ) &
  pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
# Filter summaries and concatenated HepMC.
env -u PYTHONPATH -u PYTHONHOME "$repo/myenv/bin/python" - "$job_id" "$seed_base" "$per_proc" "$nprocs" <<'PY'
import json, sys
from pathlib import Path
job, seed, per, nproc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
parts, total_attempts, total_retained = [], 0, 0
for i in range(nproc):
    p = Path(f'part_{i}.hepmc.summary.json')
    if not p.is_file():
        raise SystemExit(f'missing filter summary {p}')
    d = json.loads(p.read_text())
    if d['attempts'] != per or d['seed'] != seed + i:
        raise SystemExit(f'{p}: wrong attempts or seed')
    parts.append({'part': i, 'seed': seed + i, 'attempts': d['attempts'],
                  'retained': d['retained'], 'stage_counts': d['stage_counts'],
                  'filter_efficiency': d['filter_efficiency']})
    total_attempts += d['attempts']; total_retained += d['retained']
out = dict(name='gg_zbb_filtered_filter_summary', job=job, seed_base=seed,
           attempts_per_proc=per, nprocs=nproc, attempts=total_attempts,
           retained=total_retained, filter_efficiency=total_retained / total_attempts,
           parts=parts, filter=d.get('filter'))
Path('filter_summary.json').write_text(json.dumps(out, indent=1) + '\n')
if total_retained == 0:
    Path('filtered.hepmc').write_text('')
print(f'filtered {total_retained} / {total_attempts} attempts')
PY

retained=$(env -u PYTHONPATH -u PYTHONHOME "$repo/myenv/bin/python" -c 'import json; print(json.load(open("filter_summary.json"))["retained"])')

if (( retained > 0 )); then
  cat part_*.hepmc > filtered.hepmc
  (
    unset KEY4HEP_STACK
    set +u
    source /cvmfs/sw.hsf.org/spackages7/key4hep-stack/2023-04-08/x86_64-centos7-gcc11.2.0-opt/urwcv/setup.sh
    set -u
    export LD_LIBRARY_PATH="$runtime:$PYTHIA8/lib:${LD_LIBRARY_PATH:-}"
    "$runtime/gg_delphes_hepmc" "$runtime/idea020.tcl" "$runtime/edm.tcl" \
      "$base/idea020.root" "$base/filtered.hepmc" > "$base/delphes.log" 2>&1
  )
  mkdir -p reco
  (
    cd reco
    env -i HOME="${HOME:-/tmp}" USER="${USER:-$(id -un)}" \
      PATH="/usr/local/bin:/usr/bin:/bin" TMPDIR="${TMPDIR:-/tmp}" \
      STAGE1_INPUT_ENTRY=1 LB_NCPUS="$nprocs" \
      LB_STAGE1_MODULE="$repo/analysis/studies/analysis_preselection_b2gammagamma.py" \
      LB_RECO_CONFIG="$repo/config/b2gammagamma_reco_v5_mva.json" \
      bash "$repo/scripts/stage1_v5_job.sh" "gg_zbb_filtered_${seed_base}" 0 \
        "$base/idea020.root" > "$base/stage1.log" 2>&1
  )
  env -u PYTHONPATH -u PYTHONHOME "$repo/myenv/bin/python" \
    "$repo/studies/calo_designs/gg_zbb_filtered_score.py" \
    --stage1 "$base/reco/stage1_v5.root" --model "$model" \
    --job "$job_id" --out-dir "$base/scored" > "$base/score.log" 2>&1
  cp scored/candidates.parquet candidates.parquet
  cp scored/score_summary.json score_summary.json
else
  env -u PYTHONPATH -u PYTHONHOME "$repo/myenv/bin/python" - <<'PY'
import json
from pathlib import Path
import pandas as pd
cols = ['job','input_entry','candidate_slot','mass_gev','score','photon1_energy',
        'photon2_energy','parent1_pdg','parent2_pdg','grandparent1_pdg',
        'grandparent2_pdg','matched1','matched2','ancestry_class']
pd.DataFrame({c: [] for c in cols}).to_parquet('candidates.parquet', index=False)
Path('score_summary.json').write_text(json.dumps({
    'schema_version': 1, 'name': 'gg_zbb_filtered_score', 'job': str(__import__('os').environ.get('LXHTC_JOB_ID', '')),
    'events_processed': 0, 'events_with_candidates': 0, 'candidates': 0,
    'cuts': {}, 'truth_classes_above_cut': {}, 'score_min': None, 'score_max': None,
}, indent=1) + '\n')
PY
fi

env -u PYTHONPATH -u PYTHONHOME "$repo/myenv/bin/python" - "$job_id" "$seed_base" "$per_proc" "$nprocs" "$model" "$runtime" <<'PY'
import hashlib, json, os, sys
from pathlib import Path
job, seed, per, nproc, model, runtime = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
h = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
out = {
    'schema_version': 1, 'name': 'gg_zbb_filtered_job', 'job': job,
    'seed_base': seed, 'attempts_per_proc': per, 'nprocs': nproc,
    'attempts': per * nproc, 'model': model, 'runtime': runtime,
    'inputs_sha256': {line.split()[1]: line.split()[0] for line in Path('inputs.sha256').read_text().splitlines()},
    'outputs_sha256': {p: h(p) for p in ('filter_summary.json', 'score_summary.json', 'candidates.parquet')},
}
Path('provenance.json').write_text(json.dumps(out, indent=1) + '\n')
PY
