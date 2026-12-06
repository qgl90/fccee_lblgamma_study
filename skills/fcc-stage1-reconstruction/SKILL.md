---
name: fcc-stage1-reconstruction
description: Run and validate the Lambda-b to Lambda gamma Stage 1 (v5: candidate building, truth/ancestry, event-jet flavour tagging) on a forced decay or inclusive Z-flavour EDM4hep sample with FCCAnalyses. Use when producing candidate tuples and their provenance, or when changing the Stage 1 builder.
---

# Stage 1 v5 reconstruction

Nominal entry: `analysis/studies/analysis_preselection_v5.py` (wraps
`lb2lambda_gamma_reco_v5.py`), config `config/lb_reco_v5_training.json`
(Λ window ±12.5 MeV, 4.5–6.5 GeV, 3D vertexing, same hemisphere,
E(Λb) ≥ 10.5 GeV gate, then truth and Weaver flavour tagging). Run it through
`scripts/fccstudy.py <study> stage1 ...` → `scripts/stage1_v5_job.sh` (skill
`fcc-decay-study`). FCCAnalyses usage and batch details: skill
`fccanalysis-batch`. Variables: `docs/STAGE1_V5_FLAVTAG_VARIABLES.md`,
`studies/reconstruction/STAGE1_OBSERVABLES.md`. History v1–v4:
`docs/agents/V5_NOMINAL_CHAIN.md`.

## Contracts

- Candidates are built from reconstructed objects only (tracks, fitted PV/SV,
  photons, thrust). Truth/ancestry is attached afterwards as labels; never cut
  on it before measuring efficiency or background.
- The same one-photon builder runs on γ, η and π⁰ modes (partial reco).
- Output `events` tree: one entry per selected event, vector candidate
  branches; `eventsProcessed` parameter = denominator. Downstream tables keep
  one row per candidate with source file, `event_entry`/`stage1_entry`,
  `candidate_slot`, `candidates_in_event`.
- `event_entry` is `rdfentry_`: with `--ncpus > 1` (all Condor jobs) it is
  **not** the entry of the input EDM4hep file. Every new production sets
  `stage1.input_entry: true` in the study YAML (PI 2026-12-06). This adds
  `input_entry` (exact input entry, MT-safe) and `input_file_hash`
  (`analysis/studies/input_entry.py`). Read truth back from the input with
  `input_entry`. For older outputs use `studies/mva/entry_map.py`
  (`docs/EVENT_ENTRY_MT_REVIEW_2026-12-06.md`). `event_entry` itself is
  unchanged: it seeds the photon smearing and labels the BDT split.

## Running

- Development: ≤1,000 input events (`max_events` in the study YAML),
  distinct study name. ~3 events/s/job for inclusive Z→qq̄ with 4 threads.
- Production: `files_per_chunk` sized to the JobFlavour (v5 used 1,200
  chunks per Z flavour, ~3.7 files each, `workday`); submit with
  `stage1 submit`, then `stage1 status`; resubmit `--state failed`. Do not call
  a campaign complete while jobs are missing; the denominator is the sum of
  `eventsProcessed` over the valid outputs actually used.

## Changing the builder

Add a new named version (module + config + output names containing the
version), run old and new on the same ≤1,000 events, compare candidate
multiplicity, masses, cutflow by charge and truth categories, and write a PI
note before promoting. Keep the frozen v5 outputs untouched. If the BDT
features change, Stage 2 needs a new model (see
`studies/reconstruction/STAGE2_V5_BDT_PRODUCTION.md`).

Planned extension: an object "re-definer" step before the combiners to build
photons from truth under alternative calorimeter resolution/granularity
hypotheses; it must be a named scenario with its own outputs.
