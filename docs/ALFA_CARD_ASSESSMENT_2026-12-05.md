# ALFA Delphes card (Delphes PR #226): compatibility assessment, 2026-12-05

The ALFA card was announced by its developer by mail (2026-12-05): Delphes PR https://github.com/delphes/delphes/pull/226, branch head `0f85523` (2026-12-05).
- **Card:** `cards/delphes_card_ALFA.tcl`, added in commit `d5281cf`.
- **Pointing resolution:** commit `5518d3c`.
- **Samples:** no central ALFA samples are expected soon. The developer uses the Winter2023 IDEA samples for tests.
- **Full simulation:** a full-simulation and reconstruction chain for ALFA exists on the developer side, with truth tracking and reconstructed calorimeters. A comparison of full simulation against Delphes is of interest to them.

**PI decision (2026-12-05): treat ALFA as a major update in a separate Key4hep stack, and postpone it.** Nothing in the production chain was changed.

## Not transparent to our workflow

1. **New Delphes C++ is needed.**
   - The card uses photon pointing (`PhotonPointing`, `PointingTheta/PhiResolutionFormula`) and photon angular resolution in `DualReadoutCalorimeter`. These entered Delphes master in July 2026 (commits `aa185eb`, `a0b04c4`).
   - The card's pointing formulas also use a new variable, `delta`: the angle between the photon flight direction and the IP ray of its impact point. It exists only in the PR (`DelphesFormula` and `DualReadoutCalorimeter` changes, commit `5518d3c`).
   - Our Stage 0 stack (key4hep 2023-04-08, Delphes 3.5.1pre05) has none of this, and neither does key4hep 2026-04-08 (Delphes master of April). Checked by string search of `libDelphes.so`.
   - Run with our Delphes, the pointing and angular settings would most likely be ignored silently, producing a sample that is not ALFA.
2. **A Delphes build from the PR branch is needed,** with k4SimDelphes (`DelphesPythia8EvtGen_EDM4HEP_k4Interface`) rebuilt against it: a separate stack.
3. **Upstream IDEA has also moved.** The upstream IDEA card added photon angular and pointing resolution in July 2026 (`62c8565`). Our `cards/card_IDEA.tcl` predates this. Any ALFA vs IDEA comparison must use the same Delphes version for both cards.

## What differs from our IDEA card

**Global settings**

| | ours | ALFA |
|---|---|---|
| Magnetic field | 2.0 T | 3.0 T |
| ParticlePropagator R | 2.25 m | 2.2 m (ECAL front face) |
| ParticlePropagator HL | 2.5 m | 2.4 m |

**Modules**
- **Tracker (`TrackCovariance`):** different geometry and material.
- **`TimeSmearing`:** different settings.
- **Calorimeter (`DualReadoutCalorimeter`):** ECAL σ_E = √((0.015E)² + 0.017²E), i.e. 1.7%/√E ⊕ 1.5%, against 3%/√E ⊕ 0.5% ⊕ 2 MeV for IDEA.
  - Towers 0.01 × 0.01, |η| ≤ 2.4 (IDEA: 0.02, |η| ≤ 3).
  - Photon angular resolution: θ term √(0.80²/E + 0.52²/E² + 0.15²) mrad; φ term √(0.84²/E + 0.56²/E² + 0.15²) mrad. This is about 0.3 mrad at 10 GeV, against ≈8 mrad from the IDEA 0.02 towers.
  - Pointing resolution: tens of mrad, a function of E, η and `delta`.
- **Photon efficiency:** threshold **0.2 GeV**, against 2 GeV for IDEA.
- **Removed:** `ClusterCounting` (drift-chamber dN/dx particle identification).
- **Same as ours:** the `TreeWriter` branches, so `cards/edm4hep_IDEA.tcl` should map the output. ClusterCounting-derived quantities would be absent.

## Consequences for the current studies (no rerun done)

- **The "grainita" row of `config/calo_designs_v1.json` (11%/√E, 3 mrad) is far more pessimistic than the ALFA card** (1.7%/√E ⊕ 1.5%, ~0.3 mrad at 10 GeV, 0.01 towers, 0.2 GeV threshold). That row should be revised, or an `alfa_card` row added.
- The emulation can approximate an ALFA row: tower mode 0.01 and the energy terms are direct. The energy-dependent angular term and the 0.2 GeV threshold are not supported yet (signal side only, truth-level).
- **Expected effects:**
  - a much smaller photon direction term: narrow γγ and Λb peaks, better π⁰ vetoes;
  - the low photon threshold recovers the high-q² B→μμγ yield;
  - B = 3 T changes the tracking resolution and the low-pT acceptance (all modes).

## When resumed

1. Build the Delphes PR branch and k4SimDelphes against it in a separate key4hep-based stack.
2. Validate on the IDEA card first: same Delphes, the upstream IDEA card against our card.
3. Generate paired samples with ALFA and upstream IDEA on identical generator seeds: forced signal modes plus a Zbb private production, since no central ALFA samples exist.
4. Run Stage 1 unchanged and compare photon response, tracking, merging and the mode-level observables.
5. Optionally, the full-simulation comparison the developer offered.
