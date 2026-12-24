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

## Addendum: B0→K*0γ and Bs→γγ (original, upstream IDEA, ALFA)

**Samples:** B0→K*0γ (`Bd2KstGamma.dec`, seed 84101) and Bs→γγ (PHSP, seed 78501), 1000 events per setup. s0 is chunk 0 of the 100k production. Configs: `config/studies/delphes_setups_{kst,gg}.yaml`. Script: `compare_setups.py --modes kst,gg`. Frozen output: `docs/data/delphes_setups_compare_kst_gg_20261205.json`. These chains store no MC kinematics, so there are no photon or track resolution rows.

| B0→K*0γ | s0 | s3 upstream IDEA | s4 ALFA |
|---|---|---|---|
| events with a candidate | 0.762 ± 0.013 | 0.710 ± 0.014 | 0.730 ± 0.014 |
| events with a truth-matched candidate | 0.727 | 0.676 | 0.701 |
| candidates per event | 1.66 | 1.64 | 1.92 |
| m(Kπγ) width | 96 MeV | **32** | 43 |
| m(Kπ) width (natural-width dominated) | 38 MeV | 40 | 41 |
| median photon E | 15.8 GeV | 16.2 | 14.6 |

| Bs→γγ | s0 | s3 upstream IDEA | s4 ALFA |
|---|---|---|---|
| events with a candidate | 0.860 ± 0.011 | 0.848 ± 0.011 | **0.945 ± 0.007** |
| events with a truth-matched candidate | 0.839 | 0.839 | 0.910 |
| candidates per event | 1.11 | 1.11 | 1.63 |
| m(γγ) width | 127 MeV | **43** | 56 |

**Observations**
- The B peaks narrow by about 3× with upstream IDEA and by 2–2.3× with ALFA, against m(Bs) − m(B0) = 87 MeV. The twin separation and the limits in the calorimeter-design table were built on the old card, so they are conservative for the current upstream IDEA.
- ALFA raises the γγ efficiency by +0.085 through the 0.2 GeV photon threshold, at the cost of 1.6 candidates per event. The background consequence, in particular merged π0, needs Z→bb and π0π0 samples with the new cards.
- **Unexplained:** with upstream IDEA the K*0γ efficiency drops by 0.052 (2.7σ); with ALFA it is 0.73. Candidates are the K/π track pair or the vertex; to be checked with the cutflow.

### K*0γ efficiency drop: cutflow (PI request)

Per setup, 1000 generated events. The truth acceptance is computed from Stage 0 (`studies/field_scan/kst_truth_acceptance.py`). The selection steps come from Stage 1 rerun with the cuts relaxed one at a time (`config/studies/kst_cutflow_diag/`, `studies/field_scan/kst_cutflow_analyse.py`). All counts are cumulative. Frozen output: `docs/data/kst_cutflow_setups_20261205.json`.

| events | original | upstream IDEA | ALFA |
|---|---|---|---|
| B0→K*0(Kπ)γ in the MC record | 932 | 920 | 927 |
| K and π reconstructed as tracks | 909 | 897 | 862 |
| photon reconstructed and in the Delphes Photon list | 839 | 839 | 837 |
| truth-matched candidate: PV, vertex fit, any mass | 874 | 873 | 863 |
| + K*0 and B mass windows | 789 | 784 | 782 |
| + same hemisphere | 780 | 776 | 771 |
| + vertex χ² ≤ 25 | 780 | 776 | 771 |
| **+ flight significance ≥ 3 (nominal)** | **727** | **676** | **701** |
| K*0 flight σ (median, truth-matched) | 53 µm | **79 µm** | 63 µm |
| flight-significance median | 34 | 20 | 28 |

(The truth-acceptance rows count only decays recorded with exactly two daughters at each step, i.e. without an extra PHOTOS final-state photon: 920–932 of the 1000 events. The candidate rows count all events, so they can exceed the truth rows. The comparison between setups is unaffected.)

**Finding:**
- The whole difference sits in the last cut. Up to the vertex χ² step the three setups agree within 9 events.
- The K*0 flight distances are the same (median 1.8–2.0 mm), but the flight uncertainty is 1.5× larger with upstream IDEA and 1.2× larger with ALFA. The flight-significance ≥ 3 cut therefore removes 13% of the candidates (6% originally, 9% with ALFA).
- This is consistent with the worse charged-momentum resolution of the upstream IDEA card: its vertex-detector geometry and material give larger multiple scattering for the soft K and π.
- Bs→μμγ uses the same cut but its muons are harder; its efficiency does not drop.
- ALFA loses more tracks at the truth step (low-momentum and forward π: 49 lost against 19). It makes this up on the photon side, so its final efficiency ends up between the other two.

**Implication:** a displacement requirement from the PV stays: the signal comes from a B (about 2 mm flight), and the requirement removes prompt K/π combinations from the primary vertex. Those combinations have a significance distribution roughly independent of the resolution, so a cut at 3 keeps about the same prompt rejection on every card. The signal significance, by contrast, scales as 1/σ. The 7% loss with upstream IDEA is therefore mostly the physical cost of its worse vertexing at fixed background rejection, not a tuning artefact.

**Plan (PI agreed 2026-12-05):**
1. Keep a loose displacement preselection in Stage 1: flight significance ≥ 2–3, or a K/π d0-significance minimum.
2. Let the BDT use the flight distance and significance, the track d0 significances and the pointing as continuous inputs (already in `config/mode_bdt_features.json`).
3. Choose the preselection threshold against background at fixed Zbb rejection: on the old card with the Zbb training slice; for upstream IDEA and ALFA only once a Zbb sample with those cards exists.

## Proposed next steps (PI to decide)

1. Treat "upstream IDEA (new Delphes)" as the likely new reference card. Re-run the photon-direction part of the calorimeter emulation against it: the design table's baseline changes from ~8 mrad to ~0.4 mrad.
2. Rerun the Λb sensitivity on s3 and s4 with 10k events: the efficiency and the width are inputs.
3. Run a private Z→bb production with s3 and s4 (in Condor this needs the new stack on cvmfs-visible storage, or EOS plus a container) for the background, the photon multiplicity and the BDT inputs.
4. Run 10k-event samples to settle the Λ-width items in steps 1–2.
