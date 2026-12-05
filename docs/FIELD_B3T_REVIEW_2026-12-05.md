# 2 T → 3 T field scenario: review note (2026-12-05)

## Question

What changes for Λb→Λγ and Bs→μμγ when the IDEA solenoid field goes from 2 T to 3 T, the ALFA value? This is a step towards the ALFA comparison.

## What was run

- **Scenario card:** `config/delphes/card_IDEA_B3T.tcl`, which is `cards/card_IDEA.tcl` with `set B 3.0` and nothing else changed.
- **Stack:** key4hep 2023-04-08, Delphes 3.5.1pre05, k4SimDelphes 00-03-01.
- **Samples:** 1k events each, on the same seeds as the 2 T production.
  - Λb (`config/studies/field_b3t_pilot.yaml`): seed 72601, `Lb2LambdaGamma_trpol.dec`.
  - Bs→μμγ (`config/studies/field_b3t_pilot_mumu.yaml`): seed 75101, PHSP.
- **Stage 1:** the same configs as the 2 T calorimeter-design 100k runs.
  - `field_b3t_bzfix_{lb,mumu}.yaml` use a field-aware FCCAnalyses copy (see finding 2).
  - Each also runs a 2 T closure sample.
- **Comparison:** `studies/field_scan/compare_b3t.py` writes `outputs/studies/field_b3t_bzfix_lb/compare_b3t.json`.

## Findings

### 1. The 3 T samples from our stack are not 3 T in the tracking (invalid)

Delphes 3.5.1pre05 never passes the card field to the tracker geometry:
- `SolGeom` hard-codes `fB = 2.0`.
- `TrackCovariance` reads `Bz` but does not call `SetBz`.

As a result, track smearing and the stored d0/φ0 use 2 T helices, while the EDM4hep curvature (omega) corresponds to 3 T.

**Evidence:** Λ daughters with a production radius above 50 mm, 300 events.
- The stored d0 agrees with a 2 T helix from the MC origin (median |Δd0| 0.09 mm, |Δφ| 0.25 mrad).
- It disagrees with a 3 T helix (5.2 mm, 35 mrad).
- omega·pT gives 3.000 T.

**Fix:** Delphes master (PR #226 head `0f85523`) sets `fGeometry->SetBz(fBz)`. Any field study needs the new Delphes build: the same separate stack as ALFA.

### 2. FCCAnalyses and Delphes vertexing also hard-code 2 T

- `VertexingUtils.cc` uses `fB = 2` in 5 places.
- Delphes `VertexMore::Init` uses `Bz = 2.`. It supplies `updated_track_momentum_at_vertex`, which gives the Λ and dimuon momenta.

**Field-aware copy:** `/localdisk2/rquaglia/fcc_stacks/FCCAnalyses_bz`, the same revision as `external/FCCAnalyses` (`0315db1e2`).
- It reads `FCCANA_BZ` (default 2).
- It rescales the momenta at the vertex by Bz/2, since |p| ∝ Bz and the direction is field-independent.
- It is selected per study with `stage1.fccanalyses_dir` / per sample with `field_bz` (`scripts/fccstudy.py`, `scripts/stage1_v5_job.sh`). The production defaults are unchanged.
- **Closure:** the patched build at 2 T reproduces the production Stage 1 exactly for both modes (`closure_2T_patch_identical: true`).

### 3. Same seed does not mean the same events

The Pythia events are identical, but the forced-signal conjugate choice and the EvtGen decay share a random stream with Delphes.

| Sample | Events whose MC record stays identical |
|---|---|
| Λb | 881 / 1000 (diverges from event 887) |
| Bs μμγ | 83 / 1000 |

Detector comparisons are therefore statistical beyond the identical prefix, unless generation and detector are run in separate steps.

## Numbers (1000 generated events each; for information only, given finding 1)

| | 2 T | 3 T (pre05 Delphes, patched FCCAnalyses) |
|---|---|---|
| Bs→μμγ events with a candidate | 589 | 594 |
| Bs→μμγ truth-matched, half-68% m(μμγ) | 62.6 MeV | 63.6 MeV |
| Λb events with a candidate | 530 | 29 (displaced Λ tracks inconsistent, finding 1) |

## Limitations

- Truth-level checks.
- 1k events.
- Weaver flavour tagging was trained at 2 T.

## Proposed next step (PI to decide)

1. Generate the four setups on identical seeds with the new Delphes stack (`/localdisk2/rquaglia/fcc_stacks`):
   1. the current production;
   2. new Delphes with our IDEA card (code-only change);
   3. new Delphes with the upstream IDEA card;
   4. new Delphes with the ALFA card at 3 T.
2. Run Stage 1 with the field-aware FCCAnalyses.
3. Optionally, a 2 T/3 T pair with the new Delphes to isolate the field.
4. Report efficiencies and resolutions per mode.
