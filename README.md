# Λb → Λ⁰γ FCC-ee study

This repository separates event generation, detector response, candidate
reconstruction, and downstream studies. Start with
[`docs/REPOSITORY_GUIDE.md`](docs/REPOSITORY_GUIDE.md) for executable workflows
and [`docs/ANALYSIS_WORKFLOW.md`](docs/ANALYSIS_WORKFLOW.md) for the analysis
contracts and review gates. The local working rules are in [`AGENTS.md`](AGENTS.md).

## Main workflows

| Task | Entry point | Guide |
|---|---|---|
| **Study a decay mode through the nominal v5 chain (generation → yields)** | `scripts/fccstudy.py`, `config/studies/*.yaml` | [`docs/agents/DECAY_STUDY_WORKFLOW.md`](docs/agents/DECAY_STUDY_WORKFLOW.md), [`docs/agents/V5_NOMINAL_CHAIN.md`](docs/agents/V5_NOMINAL_CHAIN.md) |
| Run batch jobs on lxplus HTCondor (project-independent) | `tools/lxplus_htcondor/lxhtc.py` | [`tools/lxplus_htcondor/README.md`](tools/lxplus_htcondor/README.md) |
| α_γ sensitivity toys | `rootfit_mh/studies/` | [`rootfit_mh/studies/fccee_v5_shapes/README.md`](rootfit_mh/studies/fccee_v5_shapes/README.md) |
| Generate forced Λb samples | `Snakefile`, `scripts/produce_chunk.sh` | [`README_GEN.md`](README_GEN.md) |
| End-to-end generation, reconstruction, and offline analysis tutorial | [`tutorial/README.md`](tutorial/README.md) | Shell commands and output inspection |
| Reconstruct and preselect Λb candidates | `scripts/run_reco_preselection.sh`, `analysis/studies/lb2lambda_gamma_reco.py` | [`studies/reconstruction/README.md`](studies/reconstruction/README.md) |
| Run the shared v3 Stage 1 reconstruction directly or through native Condor | `analysis/studies/lb2lambda_gamma_reco.py`, `analysis/studies/analysis_preselection_zbb.py` | [`howto/stage1.md`](howto/stage1.md) |
| Apply v3 offline cuts, study vetoes, train and attach the BDT | `studies/reconstruction/prepare_offline_bdt.py`, `train_offline_bdt.py` | [`howto/stage2.md`](howto/stage2.md) |
| Prepare, validate, and submit all Winter2023 Z→bb Condor batches | `studies/reconstruction/split_input_file_list.py`, `scripts/submit_zbb_full_condor.sh` | [`tutorial/README.md`](tutorial/README.md) |
| Make analysis tables, plots, and BDT/NN studies | `studies/reconstruction/`, `scripts/run_bdt_study.sh`, `scripts/run_nn_study.sh` | [`docs/BDT_WORKFLOW.md`](docs/BDT_WORKFLOW.md) |
| Study detector resolution and acceptance | `analysis/studies/resolutions.py`, `analysis/studies/displaced_daughters.py` | [`studies/resolutions/README.md`](studies/resolutions/README.md) |
| Rebuild PI review slides | `presentations/` | [`howto/pi_review_slides.md`](howto/pi_review_slides.md) |

Generated and derived data live under ignored `outputs/`, cached central input
files under ignored `work/`, and build products under ignored `external/`.
The current nominal chain is **v5** (see the study index). The **v3** reconstruction scenario, on which v5 builds, uses
`config/lb_reco_preselection_15mev_45_65_3d.json` and
`config/lb_observables.json`. It applies the fitted Λ⁰ ±15 MeV window,
4.5–6.5 GeV Λγ mass range, configured 3D vertex/displacement cuts, and
same-thrust-hemisphere requirement. Truth is attached after candidate building.
The older `config/lb_reco_preselection_15mev_45_65.json` outputs are a
separate historical scenario. See [the study index](docs/agents/STUDY_INDEX.md)
for current frozen catalogs, prepared outputs, and PI review status.

## Historical 600-batch Winter2023 Z→bb reconstruction

The current Stage 1 **v3** native FCCAnalyses campaign uses 1,200 Condor
chunks and is described in [howto/stage1.md](howto/stage1.md). The 600-batch
instructions below document the older preselection scenario and its own
output names; do not combine its ROOT files with the v3 catalog.

The ordered source manifest is tracked at
[`config/zbb_winter2023_full_file_list.txt`](config/zbb_winter2023_full_file_list.txt).
It contains 4,398 EOS ROOT paths. The generator writes 600 batch lists, one
job card per batch, a Condor queue file, and a provenance manifest under
[`condor/zbb_winter2023_full/`](condor/zbb_winter2023_full). Each batch has 7
or 8 files. To regenerate those files from the repository root:

```bash
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/reconstruction/split_input_file_list.py \
  --input-list config/zbb_winter2023_full_file_list.txt \
  --output-dir condor/zbb_winter2023_full/batches \
  --n-shards 600 \
  --job-spec-dir condor/zbb_winter2023_full/job_cards \
  --queue-list condor/zbb_winter2023_full/jobs.txt \
  --output-root /eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/zbb_full_condor \
  --ncpus 4 --event-limit all \
  --reco-config config/lb_reco_preselection_15mev_45_65.json
```

Inspect a batch and its job settings, optionally execute that same card locally,
then validate and submit all 600 Condor jobs:

```bash
cat condor/zbb_winter2023_full/batches/file_list_chunk0.txt
cat condor/zbb_winter2023_full/job_cards/job_000.txt
# This runs a complete 7–8-file production batch; use the bounded pilot below for local smoke tests.
bash scripts/run_zbb_preselection_shard.sh condor/zbb_winter2023_full/job_cards/job_000.txt
scripts/submit_zbb_full_condor.sh --dry-run
scripts/submit_zbb_full_condor.sh
```

The submitter checks the manifest, every chunk, every card, and all 600 queue
entries before calling `condor_submit`. Outputs and scheduler logs go to
`/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/zbb_full_condor/`.
The job description assumes that the repository and EOS inputs/outputs are
mounted on Condor execute nodes. See the
[`full tutorial`](tutorial/README.md#run-one-condor-style-job-locally) for the
bounded 1,000-event local and Condor pilot, monitoring, and merge commands.
