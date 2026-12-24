# Historical 600-batch Winter2023 Z→bb reconstruction

Moved from the top-level README on 2026-12-24. Not the current chain.

The current Stage 1 **v3** native FCCAnalyses campaign uses 1,200 Condor
chunks and is described in [howto/stage1.md](../stage1.md). The 600-batch
instructions below document the older preselection scenario and its own
output names; do not combine its ROOT files with the v3 catalog.

The ordered source manifest is tracked at
[`config/zbb_winter2023_full_file_list.txt`](../../config/zbb_winter2023_full_file_list.txt).
It contains 4,398 EOS ROOT paths. The generator writes 600 batch lists, one
job card per batch, a Condor queue file, and a provenance manifest under
[`condor/zbb_winter2023_full/`](../../condor/zbb_winter2023_full). Each batch has 7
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
[`full tutorial`](../../tutorial/README.md#run-one-condor-style-job-locally) for the
bounded 1,000-event local and Condor pilot, monitoring, and merge commands.
