# Detector setups on signal modes: original vs new Delphes, upstream IDEA and ALFA (review note, 2026-12-05)

## Question

The PI asked where we should expect differences if we move from our current setup (key4hep 2023-04-08, Delphes 3.5.1pre05, our IDEA card) to the new Delphes with the updated IDEA card or the ALFA card. This matters because the central Z→bb samples have not been regenerated.

## Setup

**Modes:** Λb→Λγ (`Lb2LambdaGamma_trpol.dec`, seed 72601) and Bs→μμγ (PHSP, seed 75101). There are 1000 generated events per setup, and the efficiency denominator is generated events. The same seed does not give identical events across cards (see `docs/FIELD_B3T_REVIEW_2026-12-05.md`), so the comparison is statistical: ±0.016 on efficiencies.

| | Delphes | card | B |
|---|---|---|---|
| s0 original | 3.5.1pre05 (stack 2023-04-08) | `cards/card_IDEA.tcl` (production chunk 0, events < 1000) | 2 T |
| s1 | PR #226 `0f85523` (`tools/delphes_pr226_stack`) | our IDEA card | 2 T |
| s2 | PR #226 | our IDEA card, `set B 3.0` | 3 T |
| s3 | PR #226 | upstream `delphes_card_IDEA.tcl` at `0f85523` | 2 T |
| s4 | PR #226 | `delphes_card_ALFA.tcl` at `0f85523` | 3 T |

**Pipeline:**
- **Cards:** for the new Delphes, the cards pass through `scripts/delphes_card_tclns.py`. It rewrites Tcl globals as `$::NAME` and lowercases booleans; nothing else changes.
- **Stage 1:** the configurations are unchanged (`lb_reco_v5_calo_designs.json`, `bs_reco_v5_calo_designs.json`). It runs on the field-aware FCCAnalyses copy (`FCCANA_BZ`), whose 2 T closure is exact.
- **Configurations:** `config/studies/delphes_setups_{lb,mumu}.yaml`.
- **Script:** `studies/field_scan/compare_setups.py`.
- **Frozen output:** `docs/data/delphes_setups_compare_20261205.json`.

## Results

Mass widths are half of the central 68% interval of truth-matched candidates. The photon numbers refer to the candidate photon against its MC photon. Columns are s0 | s1 | s2 | s3 | s4.

**Λb→Λγ**

| | s0 | s1 | s2 (3 T) | s3 upstream IDEA | s4 ALFA |
|---|---|---|---|---|---|
| events with a candidate | 0.530 | 0.553 | 0.558 | 0.547 | **0.413** |
| events with a truth-matched candidate | 0.520 | 0.546 | 0.553 | 0.539 | **0.409** |
| candidates per event with a candidate | 1.06 | 1.04 | 1.04 | 1.04 | 1.22 |
| m(Λγ) width | 82 MeV | 89 | 79 | **28** | 44 |
| m(pπ) width | 0.29 MeV | 0.38 | 0.45 | 0.43 | 0.66 |
| photon δE/E | 0.93% | 0.97% | 0.94% | 0.89% | 1.57% |
| photon δη | 8.3 mrad | 8.5 | 9.2 | **0.39** | 0.46 |
| charged δp/p | 0.059% | 0.056% | 0.047% | 0.082% | 0.157% |

**Bs→μμγ**

| | s0 | s1 | s2 (3 T) | s3 upstream IDEA | s4 ALFA |
|---|---|---|---|---|---|
| events with a candidate | 0.589 | 0.583 | 0.608 | 0.577 | **0.656** |
| events with a truth-matched candidate | 0.580 | 0.575 | 0.595 | 0.573 | **0.641** |
| candidates per event with a candidate | 1.06 | 1.05 | 1.06 | 1.05 | **2.06** |
| m(μμγ) width | 63 MeV | 69 | 63 | **23** | 30 |
| photon δE/E | 1.04% | 1.06% | 1.13% | 1.14% | 1.70% |
| photon δη | 8.6 mrad | 9.0 | 8.5 | **0.47** | 0.61 |
| median photon E | 10.3 GeV | 10.0 | 9.5 | 9.7 | 8.5 |
| charged δp/p | 0.062% | 0.055% | 0.045% | 0.081% | 0.147% |

## Observations, step by step

1. **Delphes code change only (s0→s1).** Efficiencies and B-mass widths agree within the statistical errors (Λb +0.023, 1.4σ).
   - The Λ mass width goes from 0.29 to 0.38 MeV. The source has not been identified: the Kalman tracking changes or the first-hit setting between pre05 and master are candidates.
   - The old production remains usable as a reference, except at B ≠ 2 T: the old Delphes ignores the field in tracking.
2. **Field only (s1→s2, 3 T).** The momentum resolution improves (0.056% → 0.047%), and the μμγ efficiency moves +0.025 (1.6σ). The B-mass widths do not change, because they are photon-dominated.
   - The Λ mass width does not improve (0.38 → 0.45 MeV). This is unexpected; it needs a check of the momentum-at-vertex rescaling (VertexMore) with more events.
3. **Upstream IDEA (s1→s3): the largest effect on the observables.**
   - The new photon angular smearing and pointing (~0.4–0.5 mrad, against ~8.5 mrad from the 0.02 towers) narrow the B peaks by about 3×: Λb 89 → 28 MeV, Bs 69 → 23 MeV.
   - The charged momentum resolution degrades (0.056% → 0.082%), from the new vertex-detector geometry/material.
   - Efficiencies do not change.
   - **The calorimeter emulation's `idea_delphes` row (and the whole v1 design table built on the 0.02 tower direction) therefore describes the old IDEA card, not the current upstream one.**
4. **ALFA (s3→s4, together with 3 T).**
   - **Λb efficiency drops** from 0.547 to 0.413 (−25% relative). The ALFA tracker is all-silicon: 5 vertex layers at 1.3–3.6 cm, then layers only at ~0.77–0.95 m and ~1.59–1.77 m, with no drift chamber. Λ decays at radii of ~10–70 cm are measured by far fewer points.
   - The charged momentum resolution is 2× worse than upstream IDEA (0.15%), and m(pπ) is wider (0.66 MeV).
   - **The photon energy resolution is worse than IDEA** at these energies: 1.6–1.7% against 0.9–1.1%. The 1.5% constant term dominates above a few GeV. (The earlier assessment's "better ECAL" holds only at low energy.)
   - The photon direction is as good as upstream IDEA (0.46–0.61 mrad). The B peaks (Λb 44 MeV, Bs 30 MeV) are therefore much narrower than in the old card but wider than upstream IDEA.
   - **The 0.2 GeV photon threshold** (against 2 GeV) recovers soft photons: μμγ efficiency +0.08, a lower median photon energy, and about 2 candidates per event (more photon combinations). This raises the efficiency and the combinatorics; the background consequence needs a Z→bb sample.
   - **Emulation closure:** the `alfa_card` emulation row (`calo_designs_v2`) gave a 47 MeV Λb window width on the old sample, against 44 MeV in the full ALFA Delphes. They agree for the photon part; the emulation does not include the tracker change or the efficiency loss.

## Limitations

- The results come from 1k-event samples, are not paired event by event, and use PHSP (μμγ) or the nominal (Λb) decay models.
- Stage 1 selections are those tuned on the old IDEA card. In particular, the photon energy and multiplicity cuts were not re-optimised for the 0.2 GeV threshold.
- The Weaver flavour tagger was trained at 2 T on the old card.
- The Λ-width effects in steps 1–2 are not understood yet.
- There is no Z→bb sample with the new setups, so background statements are not possible from these samples.

## Proposed next steps (PI to decide)

1. Treat "upstream IDEA (new Delphes)" as the likely new reference card. Re-run the photon-direction part of the calorimeter emulation against it: the design table's baseline changes from ~8 mrad to ~0.4 mrad.
2. Rerun the Λb sensitivity on s3 and s4 with 10k events: the efficiency and the width are inputs.
3. Run a private Z→bb production with s3 and s4 (in Condor this needs the new stack on cvmfs-visible storage, or EOS plus a container) for the background, the photon multiplicity and the BDT inputs.
4. Run 10k-event samples to settle the Λ-width items in steps 1–2.
