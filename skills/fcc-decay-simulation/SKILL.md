---
name: fcc-decay-simulation
description: Define and validate a named EvtGen decay file and produce Delphes EDM4hep events (Stage 0) for an FCC-ee study, including a new PHSP or amplitude scenario or a new detector card. Use for generation work, not for reconstruction or selection.
---

# Stage 0 decay simulation

Run through `scripts/fccstudy.py <study.yaml> stage0 ...` (skill
`fcc-decay-study`); it calls `scripts/produce_chunk.sh` per chunk. Background:
`howto/delphes_production.md`, `README_GEN.md`.

1. **Name the scenario.** Keep PHSP, a theory amplitude model and a detector
   card variant as separate scenarios. Record sources for HELAMP magnitudes,
   phases, charge conjugation and forced branching.
2. **Write the `.dec`** in `evtgen/`. Force only aliased particles
   (`Alias MyLambda Lambda0` … `Decay MyLambda`); a global `Decay Lambda0`
   changes every Λ in the event (the historical PHSP file does this — note it
   when comparing PHSP to Physics). Check the CP-conjugate alias block.
3. **Study YAML sample:** `type: forced`, `decay_file`, `events_per_chunk`,
   `chunks`, a fresh `seed_base`, optional `signal_pdg`/`signal_alias`/
   `pythia_card`/`delphes_card`/`edm4hep_card`/`setup` (else the
   `generation:` defaults). Generic samples need no code change:
   `produce_chunk.sh` takes them through `LB_DECAY_FILE` etc.
4. **Pilot ≤1,000 events** (`stage0 local`). Check the production log
   (`<output_root>/stage0/<sample>/logs/*.production.log`: settings line,
   sha256 of decay file and cards, stack, host), the exact `events` count, and
   direct-chain/charge counts (`studies/reconstruction/audit_generated_forced_chain.py`).
   For a spin model compare generated cos θp with the stated prediction.
5. **Production** only after the pilot: more `chunks`, `stage0 submit`
   (longlunch fits 10k events/chunk). Freeze the output list.

## Detector-card scenarios

The ECAL resolution, photon efficiency and thresholds live only in the Delphes
card (`cards/card_IDEA.tcl`: `ECalResolutionFormula` ~l.556,
`PhotonEfficiency` ~l.646, `RandomSeed 123` l.1 — identical Delphes seed in
every chunk). For a variant: copy the card under a scenario name, record the
diff and source, set `delphes_card:` for those samples, regenerate Stage 0,
and rerun the identical Stage 1/2/yields. Central Z→qq̄ samples cannot be
re-simulated (no HepMC); say so and propose private production or an
explicitly labelled offline re-definition. Never present a reweighted plot as
a regenerated detector scenario.
