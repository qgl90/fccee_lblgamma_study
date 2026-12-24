# Agent workflow for a decay study (nominal v5 chain)

The PI states the physics question and decides whether a decay model,
detector scenario or selection becomes a reference. An agent carries out the
smallest reproducible comparison and records the evidence at each gate.

| Need | Where |
|---|---|
| What was run for the current result, outputs, open issues | [`V5_NOMINAL_CHAIN.md`](V5_NOMINAL_CHAIN.md) |
| Step-by-step agent recipe | [`skills/fcc-decay-study/SKILL.md`](../../skills/fcc-decay-study/SKILL.md) |
| Stage 0 / Stage 1 specifics | [`fcc-decay-simulation`](../../skills/fcc-decay-simulation/SKILL.md), [`fcc-stage1-reconstruction`](../../skills/fcc-stage1-reconstruction/SKILL.md) |
| FCCAnalyses and HTCondor mechanics | [`fccanalysis-batch`](../../skills/fccanalysis-batch/SKILL.md), [`tools/lxplus_htcondor`](../../tools/lxplus_htcondor/README.md) |
| Sensitivity (α_γ toys) | [`fcc-sensitivity-study`](../../skills/fcc-sensitivity-study/SKILL.md) |
| Contracts and review-note template | [`../ANALYSIS_WORKFLOW.md`](../ANALYSIS_WORKFLOW.md) |

## The loop

```
.dec file / central sample ─► study YAML (config/studies/<name>.yaml)
   stage0  EvtGen+Pythia+Delphes   scripts/produce_chunk.sh            (forced modes)
   stage1  v5 reco+truth+flav.tag  scripts/stage1_v5_job.sh → fccanalysis
   stage2  frozen v5 BDT filter    scripts/condor_v5_stage2_worker.sh
   yields  final selection × normalisation → <output_root>/yields/<sel>.json
   (sensitivity) rootfit_mh/studies/fccee_v5_shapes
```
`scripts/fccstudy.py <yaml> <stage> prepare|local|submit|status`; every
stage is an lxhtc task (same job wrapper locally and on Condor, per-job
status and logs, resubmit by id). Provenance accumulates in
`<output_root>/study_manifest.json`.

## Gates

1. **Start:** study name, decay incl. charge conjugate, model, role, card,
   reconstruction version, unchanged comparison, PI question, branching
   chain with sources, new seed range. ≤1,000 events unless the PI asks.
2. **Stage 0 handoff:** EDM4hep paths, seeds, events per chunk, production
   logs with decay/card hashes, direct-chain and charge counts. Forced
   counts are conditional samples, not physical yields.
3. **Stage 1 handoff:** `eventsProcessed` per chunk (the denominator),
   selected events, candidate rows, truth-matched rows; same schema across
   chunks. Truth is a label, never a cut, before efficiencies are measured.
4. **Stage 2/yields:** per sample files, processed events, raw candidates and
   events after the selection, weight per candidate and normalisation
   factors; sparse backgrounds quoted with the 3-event floor. Compare to the
   unchanged baseline (`config/studies/lbgamma_v5_production.yaml`).
5. **PI note:** question, assumption, exact comparison and commands, counts
   with denominators, observed effect, limitation, proposed next step. Update
   the study index and the relevant howto in the same change.

## Operational rules

- New samples never use the BDT training labels (`signal/zbb/zcc/zss`); the
  driver enforces it. Training-label splits are only for the frozen
  training outputs.
- Outputs: `outputs/studies/<name>` for development, EOS for production;
  never only `/tmp`. Task dirs on AFS (`work/condor_tasks/<name>`).
- A changed shared code path must keep the production regression
  (`lbgamma_v5_production.yaml yields`) identical.
- Keep every scenario under its own name; never overwrite a frozen output.
