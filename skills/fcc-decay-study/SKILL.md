---
name: fcc-decay-study
description: Use when asked to study a (new) decay mode or background sample with FCC-ee Delphes inputs end to end - supplied .dec file or central Z->qq sample -> Stage 0 EvtGen/Delphes -> Stage 1 reconstruction with truth and flavour tagging -> Stage 2 frozen BDT -> final selection and normalised expected yields - locally or on lxplus HTCondor.
---

# Studying a decay mode through the nominal v5 chain

Driver: `scripts/fccstudy.py` with one study YAML under `config/studies/`.
Run it with `env -u PYTHONPATH -u PYTHONHOME myenv/bin/python` from the repo
root. Templates: `config/studies/lbgamma_v5_smoke.yaml` (all stages, 1k
events) and `config/studies/lbgamma_v5_production.yaml` (yields only, frozen
EOS outputs). Background: `docs/agents/V5_NOMINAL_CHAIN.md`. Batch details:
skills `lxplus-htcondor`, `fccanalysis-batch`. Rules: `AGENTS.md`.

## 0. Frame the study (before any job)

State: decay chain incl. charge conjugate, model (PHSP or named HELAMP),
role (`signal`, `acceptance`, `feeddown`, `background`), detector card,
reconstruction version (v5), comparison baseline, and the PI question.
Write the branching-fraction chain with sources. Pick a new study name and
seed range (grep `seed_base` in `config/` to avoid overlaps).

## 1. Decay file (skill `fcc-decay-simulation`)

Put the `.dec` in `evtgen/` under a scenario name. Use an `Alias` for every
particle you force (an un-aliased `Decay Lambda0` forces *all* Λ in the
event). The signal particle and alias are per-sample keys `signal_pdg`,
`signal_alias` (defaults 5122 / `Lambdab0_SIGNAL`; the Pythia card
`cards/p8_ee_Zbb_ecm91_EVTGEN.cmd` produces Z→bb̄ — change `pythia_card` for
other production).

## 2. Study YAML

```yaml
study: <name>
output_root: ${PWD}/outputs/studies/<name>        # or /eos/... for production
task_root:   ${PWD}/work/condor_tasks/<name>        # must be on AFS for Condor
batch: {accounting_group: group_u_FCC.local_gen}
generation: {pythia_card: ..., delphes_card: cards/card_IDEA.tcl, edm4hep_card: cards/edm4hep_IDEA.tcl}
stage1: {module: analysis/studies/analysis_preselection_v5.py, reco_config: config/lb_reco_v5_training.json, ncpus: 4}
stage2: {model_dir: <EOS>/stage2_v5_bdt0p4_20261007/model, score_cut: 0.4}
normalisation: {constants: {N_Z: 6.0e12, B_Zbb: 0.15, ...}}
selection: {name: lambda3_arm_narrow, scenario: lambda3_arm_narrow, bdt_cut: 0.9968377223398316, mass_window: [5.4, 5.9]}
samples:
  my_mode:            # forced: generated here
    type: forced
    role: feeddown
    decay_file: evtgen/MyMode.dec
    events_per_chunk: 1000      # dev: <= 1000 total unless the PI asks
    chunks: 1
    seed_base: 123401
    normalisation: [N_Z, B_Zbb, two_b_hadrons, f_Lb, B_mode, B_L_ppi]
  zbb:                # central: existing Delphes files
    type: central
    role: background
    input_glob: /eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zbb_ecm91/events_*.root
    files_per_chunk: 4
    max_chunks: 1        # omit for all
    max_events: 1000     # omit for all
    normalisation: [N_Z, B_Zbb]
```
`type: edm4hep` + `stage2_dir:` points at existing outputs (yields only).
Never give a new sample a BDT training label (`signal/zbb/zcc/zss`); the
driver refuses and labels new samples so all their events count.

## 3. Run, smallest first

```bash
F="env -u PYTHONPATH -u PYTHONHOME myenv/bin/python scripts/fccstudy.py config/studies/<name>.yaml"
$F plan
$F stage0 local -j 4          # or: stage0 submit --dry-run ; stage0 submit
$F stage1 local -j 4          # fccanalysis v5 module, 4 threads/job
$F stage2 local -j 4          # frozen RBDT model, ROOT 6.36 via myenv
$F yields --workers 8         # -> <output_root>/yields/<selection>.json
$F stage1 status              # per stage: counts, failed ids, output root
```
Each stage is an lxhtc task in `<task_root>/<stage>`; inspect a job with
`python3 tools/lxplus_htcondor/lxhtc.py logs <task_root>/<stage> <id> --err`,
resubmit with `$F <stage> submit --state failed`. Re-running `prepare`/`local`
/`submit` only redoes jobs that are not done. Measured on lxplus-class nodes:
Stage 0 ≈ 0.1 s/event, Stage 1 v5 ≈ 3 events/s (flavour tagging dominates)
for inclusive Z→qq̄ — size chunks so a job fits its JobFlavour.

## 4. Validate each handoff before the next stage

- Stage 0: entries == events_per_chunk (checked by `produce_chunk.sh`);
  production log line 1 = settings, then sha256 of .dec/cards. Count complete
  direct chains and both charges (`audit_generated_forced_chain.py`).
- Stage 1: `eventsProcessed` per chunk; candidate rows; truth-matched rows.
- Stage 2: `.stage2.json` sidecar counters; `v5_bdt_split == -1` for new samples.
- Yields: every sample lists files, `events_processed`, raw candidates/events,
  weight per candidate, normalisation factors. Fewer than 3 raw background
  candidates → quote `expected_floor`.

## 5. Report (PI note)

Question, scenario names, exact commands and study YAML hash
(`<output_root>/study_manifest.json`), generated / processed / selected
counts with denominators, expected yield ± MC stat, comparison to the
unchanged baseline (`lbgamma_v5_production` yields), limitations, next step.
For the sensitivity impact use skill `fcc-sensitivity-study`.

## Regression check (run after changing shared code)

`$F` with `config/studies/lbgamma_v5_production.yaml yields --workers 32` must
reproduce S = 328,223, Zbb 91,002, Zcc 12,362, Zss 5,341, Λη 22,708,
Λπ⁰ 179 and FoM 490.59 (published `fom_scan_20261007.json`).
