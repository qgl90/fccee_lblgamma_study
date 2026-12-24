# Calorimeter cards, truth-based container emulation and twin-peak closure (2026-12-17)

## Purpose

This note documents (1) which Delphes calorimeter cards are used, (2) what
truth-based container emulation rebuilds and preserves, (3) the exact
scenario-suffixed containers downstream code must read, and (4) the first
B_s -> gamma gamma and B^0 -> gamma gamma card-vs-emulation closure on the
1k IDEA signal samples.

It is the whole-event companion to
`docs/CALO_EMULATION_REVIEW_2026-12-05.md` (per-candidate smearing) and
`docs/DELPHES_SETUPS_REVIEW_2026-12-05.md` (card-to-card detector changes).

**At a glance:** one fixed Stage-0 card is enough to produce scenario-suffixed
photon containers for every design. The emulator rebuilds photon energy,
direction, merging, threshold, acceptance and Delphes PR226 photon pointing
from truth; it preserves non-photon objects. The card-closure controls also
implement photon efficiency, the post-smearing ECAL significance cut, the
impact-point ray, and separate energy/eta-dependent theta/phi smearing.
Tracking, vertexing, material, PID, electron response and unrelated shower
overlaps remain those of the input card. Current closure: 1k B_s/B^0 -> gamma
gamma old IDEA vs `idea_delphes` (KS p = 0.90/0.50), plus exact
photon-response closures on the 1k upstream IDEA and ALFA card pilots
(selected-photon ratio 1.0035/1.0027; candidate-mass KS p = 0.93/0.43).
Pointing is exposed per B -> gamma gamma candidate as `gg_mass_pointing`, the
per-photon pointing direction/errors and pointing-vs-reco/line-IP diagnostics;
card samples need a converter that writes the official EDM4hep Cluster pointing
fields. Wired downstream for B -> gamma gamma only; other modes need the
builder switch.

![Container emulation flow](../studies/calo_designs/figures/calo_container_emulation_flow_20261217.svg)

Web version with tables and closure plots:
`https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/detector_setups.html#container-emulation`.
Fixed-card Stage-0 samples available for reuse are inventoried in
`docs/data/fixed_card_samples_20261217.json` and on the page at
`.../detector_setups.html#fixed-card-samples`.

## 1. Delphes cards and what they model

### Reference and comparison cards

| Card | Role | ECAL energy resolution | Acceptance / granularity | Photon threshold / efficiency | Photon direction |
|---|---|---|---|---|---|
| `cards/card_IDEA.tcl` | **Reference** for central winter2023 and the local 1k twin samples; 2 T | `sqrt(0.03^2 E + 0.005^2 E^2 + 0.002^2)` | `EtaMax = 3.0`, `EtaPhiRes = 0.02` eta-phi towers | 0 below 2 GeV; 99% for `|eta| <= 3.0`; isolation block `DeltaRMax = 0.5`, `PTRatioMax = 9999` | No angular-smearing block; tower-level direction (uniform in tower, 0.02/sqrt(6) = 8.2 mrad, matched to hit positions) |
| `config/delphes/card_IDEA_pr226_0f85523.tcl` | Upstream IDEA card (Delphes PR #226), 2 T | Same IDEA formula: 3%/sqrt(E) + 0.5% + 2 MeV | `EtaMax = 3.0`, `EtaPhiRes = 0.02` | 2 GeV threshold, 99%, isolation block | `PhotonAngularSmearing true`; theta formula `0.78^2/E + 0.68^2/E^2 + 0.07^2` (barrel, mrad^2), phi formula with 0.85/1.20/0.12; pointing enabled |
| `config/delphes/card_ALFA_pr226_0f85523.tcl` | ALFA/GRAiNITA card, 3 T | `sqrt(E^2 0.015^2 + E 0.017^2)` in the card: 1.7%/sqrt(E) + 1.5%, no noise term in the formula | Calorimeter `EtaMax = 2.4`, `EtaPhiRes = 0.01`; photon efficiency writes up to `|eta| <= 3.0` but towers stop at 2.4 | 0 below 0.20 GeV; 99% above 0.20 GeV | Theta/phi formulas `0.80^2/E + 0.52^2/E^2 + 0.15^2` etc; pointing formula |
| `config/delphes/card_IDEA_egamma0p5gev.tcl`, `...1gev.tcl` | Threshold scan cards | Same 3%/sqrt(E) + 0.5% + 2 MeV | 0.02 | Threshold 0.5 or 1.0 GeV; 99% | Original tower treatment |
| `config/delphes/card_IDEA_gran010.tcl`, `...gran040.tcl` | Granularity scan cards | Same 3%/sqrt(E) + 0.5% + 2 MeV | `EtaPhiRes = 0.01` or `0.04` | 2 GeV | Original tower treatment |
| `config/delphes/card_IDEA_ecalstoch015.tcl`, `...ecalstoch060.tcl` | Stochastic-term scan cards | 1.5% or 6.0%/sqrt(E) + 0.5% + 2 MeV | 0.02 | 2 GeV | Original tower treatment |

The card also contains tracking, electron and muon efficiency/isolation and
hadronic response modules. Those are *not* changed by the photon-container
emulator.

### Card vs emulation: the same physics knobs

`config/calo_designs_v3.json` is the frozen emulation design table. Its
`idea_delphes` row is the **old IDEA card** reference:

- `stochastic = 0.03`, `constant = 0.005`, `electronics = 0.002`;
- `merge_mode = tower`, `merge_size = 0.02` (eta-phi towers);
- `angular = -1` with tower mode -> uniform-in-tower direction;
- `threshold_gev = 2.0`.

The emulator uses the same energy-resolution form

```
sigma_E/E = sqrt(stochastic^2/E + constant^2 + electronics^2/E^2)
```

and the same tower binning. It is a truth-level rebuild, not a rerun of
Delphes: independent random seeds replace the card's random smearing;
tracking, vertexing, non-photon response and shower overlaps with unrelated
particles remain those of the input card sample. For card closure, the
emulator additionally applies the card's 99% photon efficiency (optional),
`ECalMinSignificance = 2` after energy smearing, the impact-point ray, and
separate energy/eta-dependent theta/phi smearing (`angular_model = 1` for
upstream IDEA, `2` for ALFA). The card isolation block has `PTRatioMax = 9999`
and is effectively inert; no isolation rejection is needed for these two
cards. This is enough for a **statistical closure** of the photon response and
derived diphoton candidates, not for an event-by-event identity test.

The upstream IDEA card and ALFA card have additional detector-materials and
tracking differences outside the photon container emulator. The v3 table's
`idea_crystal` row remains a physics approximation (upstream IDEA theta
formula, isotropic, 10 mm merge), not an exact card row. ALFA/GRAiNITA in v3
keeps `threshold_gev = 2.0`; exact card closure uses the separate
`config/calo_designs_card_closure.json` rows (`threshold_gev = 0.2` for ALFA,
`eta_max = 2.4`, 0.01 towers).

> 2026-12-23: superseded by `analysis/emulation/` (see its README), which reproduces this engine bit for bit
> with the v3 settings. The files named below are frozen.

## 2. What the container emulator reads and writes

Implementation: `analysis/studies/calo_container_emulation.h` (C++ event
rebuild) and `analysis/studies/calo_container_emulation.py` (RDataFrame
`attach` and column naming). Downstream B->gamma gamma integration is
`b2gammagamma_reco.build_dataframe(..., container_design=name)`.

### Read-only inputs (truth shared by all scenarios)

| Raw EDM4hep column | Use |
|---|---|
| `Particle` | Truth `MCParticle` pool; stable photons (`PDG 22`, `generatorStatus == 1`) and pi0/eta parents |
| `Particle#0.index`, `Particle#1.index` | Parent/daughter index tables for finding pi0/eta siblings |
| `MCRecoAssociations#0.index`, `#1.index` | Reco-to-MC links identifying the truth photons already linked to an input reco photon |
| `ReconstructedParticles` | Input reco collection; non-photon objects are copied, photons removed and rebuilt |
| `Photon#0.index` | Input selected-photon indices; only used to seed the truth pool and for diagnostics |
| `Electron#0.index` | Input electron indices (ObjectID indices into input `ReconstructedParticles`); remapped into the rebuilt collection |
| `EFlowPhoton`, `Photon#0`, `Electron#0` | Raw card outputs; **not rebuilt**; do not use them downstream with an emulated scenario |

### Scenario outputs

For each design `<name>`, `cce.attach(df, designs, prefix="calo")` defines
both the legacy short columns and explicit scenario-suffixed aliases:

| Raw container / index | Scenario column (use downstream) | Legacy column |
|---|---|---|
| `ReconstructedParticles` | `ReconstructedParticles_<name>` | `calo_particles_<name>` |
| `Photon#0.index` | `SelectedPhotons_<name>` | `calo_photons_<name>` |
| `Electron#0.index` | `Electrons_<name>` | `calo_electrons_<name>` |
| `MCRecoAssociations#0.index` | `AssocReco_<name>` | `calo_assoc_reco_<name>` |
| `MCRecoAssociations#1.index` | `AssocMC_<name>` | `calo_assoc_mc_<name>` |
| `Particle`, parent/daughter indices | unchanged shared truth | unchanged |

`calo_container_<name>` is the temporary C++ `EmulatedEvent` struct; its
diagnostic counters are `calo_n_reco_photons_<name>`,
`calo_n_unmatched_reco_photons_<name>`, `calo_n_mc_photons_<name>`,
`calo_n_clusters_<name>`, `calo_n_selected_<name>`,
`calo_n_merged_<name>`, `calo_n_input_selected_<name>`,
`calo_n_electrons_<name>` and `calo_n_electrons_dropped_<name>`.

`SelectedPhotons_<name>` contains indices into
`ReconstructedParticles_<name>` (same semantics as `Photon#0.index` for the
raw collection). `Electrons_<name>` contains remapped indices into the same
rebuilt collection; the electron four-momenta themselves are copied from the
input card. `AssocReco_<name>` / `AssocMC_<name>` are the new association
pairs: non-photon objects keep their truth links and rebuilt photon clusters
link to all merged truth photons.

### Rebuild algorithm, in code order

1. Remove input photon entries (`type == 22` or in `Photon#0.index`) from the
   copied collection.
2. Build the truth photon pool. Default since 2026-12-18 (`truth_pool: all`):
   every final-state photon in the design acceptance. Legacy `linked` mode:
   photons linked to input reco photons, plus final-state photon siblings of a
   pi0/eta parent of a linked photon. This lets the emulator either resolve or re-merge pi0/eta
   showers according to the design.
3. Order the pool by true energy (descending; ties by MC index) and cluster
   it:
   - `merge_mode: tower`: same `eta / merge_size`, `phi / merge_size` bin;
   - `merge_mode: distance`: impact point on the ECAL front face
     (barrel `r = 2250 mm`, endcap `|z| = 2500 mm`) within `merge_size` mm.
4. Smear each truth cluster once with the design energy and angular
   parameters, using deterministic seed
   `(event_entry, seed MC photon, design tag)`.
5. Keep the smeared clusters in the rebuilt particle collection; apply
   `threshold_gev` to form `SelectedPhotons_<name>`.
6. Copy non-photon input particles unchanged, remap their association pairs
   and remap `Electron#0.index` into `Electrons_<name>`.

### Tunable parameters and current values

| Parameter | Where | Current v3 / card value | Meaning |
|---|---|---|---|
| Acceptance | `eta_max` in a design dict, or `cce.attach(..., eta_max=...)` default | default 3.0; original and upstream IDEA 3.0; ALFA geometry 2.4 | Truth photon `|eta|` acceptance; not an efficiency map |
| Low photon threshold | `threshold_gev` per design | 2.0 GeV for v3 rows; ALFA card 0.2 GeV; threshold-scan cards 0.5/1.0 GeV | Selection threshold after smearing; clusters below threshold remain in the rebuilt collection but not in `SelectedPhotons_<name>` |
| High-energy cut | `energy_max_gev` per design, default none | no upper cut in either card (`1e300` = off) | Optional analysis-level upper selection cut; not a card parameter |
| Energy resolution | `stochastic`, `constant`, `electronics` | IDEA 0.03 / 0.005 / 0.002; GRAiNITA 0.017 / 0.015 / 0.0 | `sigma_E/E = sqrt(s^2/E + c^2 + n^2/E^2)` |
| ECAL significance | `ecal_min_significance` | 0 for v3; 2.0 in both exact card rows | Delphes `ECalMinSignificance` applied after energy smearing; re-evaluated at the smeared energy |
| Photon efficiency | `efficiency` | 1.0 for v3; 0.99 in both exact card rows | Bernoulli efficiency applied when forming `SelectedPhotons_<name>`; clusters stay in the rebuilt collection |
| Granularity / merging | `merge_mode`, `merge_size` | IDEA tower 0.02; crystal 10 mm; CLD/ALLEGRO/best 5 mm; GRAiNITA tower 0.01 | Tower bin or ECAL-face distance in mm |
| Angular resolution | `angular_model` / `angular` / `angular_a/b/c` | v3 rows keep old isotropic or single-term models; card rows `1` = upstream IDEA, `2` = ALFA | Card models use separate theta/phi energy- and eta-dependent formulas, tower-centre eta, and smearing about the impact-point ray |
| Geometry for impact | `geometry_r_mm`, `geometry_z_mm` | default 2250/2500; ALFA 2200/2400 | ECAL front-face geometry used for the impact point and pointing-ray baseline |
| Pointing | `pointing_model` | 0 off; 1 upstream IDEA; 2 ALFA in `config/calo_designs_card_closure.json` | Delphes fills `Candidate::PositionError/DecayPosition`; the emulator now rebuilds the same pointing direction and resolutions from truth and writes per-photon arrays. They do not change photon 4-momenta. Card samples need the official k4SimDelphes Cluster pointing mapping (see below); old pilots leave the fields zero and downstream returns `-999` |
| Isolation | card block | `PTRatioMax = 9999` in both cards | Effectively inert for these two cards; no isolation rejection required |

### Photon pointing: official path and downstream observable

**Delphes PR #226.** `DualReadoutCalorimeter::SmearPhotonDirection` forms
two energy-weighted vectors from the tower's MC constituents:

- `impact`: constituent positions on the ECAL front face;
- `flight`: constituent momentum directions;
- `delta = flight.Angle(impact)` (flight versus the IP ray of the impact).

It smears the reconstructed photon direction around the impact-point ray with
`PhotonThetaResolutionFormula` / `PhotonPhiResolutionFormula`, and the
vertex-agnostic pointing direction around the true `flight` direction with
`PointingThetaResolutionFormula` / `PointingPhiResolutionFormula`. The results
are stored in `Candidate::PositionError` (`sigmaTheta, sigmaPhi,
sigmaThetaP, sigmaPhiP`) and `Candidate::DecayPosition` (`thetaP, phiP,
sigmaE`); `TreeWriter` writes them to the `Tower` fields `ThetaP`, `PhiP`,
`ErrorThetaP`, `ErrorPhiP`, `ErrorTheta`, `ErrorPhi`.

**Official EDM4hep conversion.** k4SimDelphes commit `d1fdf5a` adds the
pointing mapping in `DelphesEDM4HepConverter::processClusters`:
`cluster.setITheta(ThetaP)`, `cluster.setIPhi(PhiP)`,
`cluster.setDirectionError({ErrorPhiP^2, 0, ErrorThetaP^2})`,
`cluster.setPositionError(positionCovFromAngles(position, ErrorTheta,
ErrorPhi))` and `cand.setReferencePoint(position)`. The
`ReconstructedParticle` points to the cluster through the
`ReconstructedParticles#0` relation (`EFlowPhoton` collection ID 12 in the
current files). Older converters used for the existing pilot samples do not
write these fields, so a card pilot shows `gg_pointing_valid = 0`.

**Our implementation.** `calo_emulation.h` adds `pointing_model = 1` (IDEA) and
`2` (ALFA/GRAiNITA) and evaluates the same card formulas, including the
ALFA `delta`-dependent term and `cosh(eta)` factor for phi. The container
emulator writes, per rebuilt particle,
`calo_pointing_theta_<name>`, `calo_pointing_phi_<name>`,
`calo_pointing_sigma_theta_<name>`, `calo_pointing_sigma_phi_<name>`,
`calo_pointing_hit_x/y/z_<name>` and `calo_pointing_valid_<name>` (all aligned
with `ReconstructedParticles_<name>`). `b2gammagamma_pointing.h` reads either
those arrays or card `EFlowPhoton` clusters via
`ReconstructedParticles#0.index` / `collectionID`, then writes per candidate:

| Branch | Definition |
|---|---|
| `gg_mass_pointing` | Diphoton invariant mass using the two photon energies and the pointing directions instead of the reco directions; `-999` if either pointing is unavailable |
| `gg_pointing_opening_angle` | Opening angle between the two pointing directions |
| `gg_pointing_valid`, `gg_photon1/2_pointing_valid` | Both / per-photon pointing availability |
| `gg_photon1/2_pointing_theta`, `...phi`, `...sigma_theta`, `...sigma_phi` | Pointing direction and Gaussian resolution |
| `gg_photon1/2_pointing_reco_angle_mrad` | Angle between the reconstructed photon momentum and pointing direction |
| `gg_photon1/2_pointing_ip3d_mm`, `...ipxy_mm` | Line impact parameters of the pointing line through the hit, relative to the origin; diagnostic only (no Stage-1 PV, no significance) |
| `gg_photon1/2_pointing_hit_x/y/z_mm` | Hit position used as the line anchor |

The emulator's hit anchor is its truth impact point; the card path uses the
`Cluster.position` written by the converter. `delta` in the emulator is
flight versus impact; because B decays are displaced, this differs from the
origin-based reco angle and is retained in the pointing resolution formula.

### Electrons, pi0 and bremsstrahlung

- **Electrons:** `Electron#0.index` is retained and remapped; the card's
  electron 4-momenta are preserved. No electron re-smearing or brem recovery
  is implemented. The original IDEA card reconstructs electrons from
  `TrackSmearing` (with `ElectronScaleFactor 1.25`) and filters with
  `ElectronEfficiency` (0 below 2 GeV, 99% for `|eta| <= 3.0`). On the two
  1k twin samples, 182 (Bs) and 147 (Bd) electrons were present; all linked
  to a stable truth electron and no index pointed outside the collection.
  Their relative momentum residual against the linked truth electron has
  mean `3e-5` / `1.7e-4` and standard deviation `1.48%` / `1.52%` (card-level
  baseline; high-momentum electrons).
- **pi0 / eta:** these are not stored as neutral reconstructed particles in
  the EDM4hep Delphes output (the encountered types are 0 = charged tracks,
  22 = photons, 130 = K0L/neutral hadrons). A pi0 is rebuilt downstream by
  pairing photons, so the rebuilt photon collection is the new pi0 input;
  pi0/eta photon siblings are pooled by the emulator. No separate `pi0`
  scenario collection is produced.
- **Brem recovery:** the original IDEA card has no explicit brem-recovery
  module; bremsstrahlung/energy loss is folded into tracking/material
  response. An emulator could later apply an electron response and
  brem-recovery transfer function per calorimeter, but that is currently
  **not implemented** and should be treated as an experimental extension,
  not as a validated closure.

### Limitations of truth-based redefinition

- It **cannot** reproduce detector hits, tracking, vertexing, conversions,
  material interactions, shower overlap with unrelated particles, or
  reconstruction inefficiencies; those stay from the input card sample.
- It **cannot** validate the absolute card photon efficiency or isolation;
  the closure selected count is therefore systematically high by the
  missing ~1% efficiency (and subject to independent smearing seeds and
  tower-boundary/threshold differences).
- It **can** compare against a dedicated card sample of the same design for
  photon energy/angular response and diphoton mass at the distribution
  level, and it can produce all design variants on one central sample
  without regenerating Delphes events. The comparison is statistical, not
  event-by-event.

## 3. Twin-peak closure: Bs and B^0 -> gamma gamma

Samples: local 1k Stage-0 IDEA card samples (original `cards/card_IDEA.tcl`):

- Bs: `outputs/studies/bs2gammagamma_v5_smoke/stage0/bs2gammagamma_phsp/chunks/bs2gammagamma_phsp_nev1000_chunk0_IDEA_edm4hep.root`
- B0: `outputs/studies/b2gammagamma_v5_calo_pilot/stage0/bd2gammagamma/chunks/bd2gammagamma_nev1000_chunk0_IDEA_edm4hep.root`

Both use 1,000 events and `idea_delphes` (`eta_max = 3.0`, 2 GeV threshold,
0.02 tower, 3%/sqrt(E) + 0.5% + 2 MeV). The nominal branch is the card output;
the emulated branch is the rebuilt container. Configs:
`config/calo_container_closure_bs2gg.json` and
`config/calo_container_closure_bd2gg.json`. Output ntuples:
`outputs/analysis/studies/calo_container_closure_bs_1000.root` and
`..._bd_1000.root`.

### Closure summary

| Quantity | Bs card | Bs rebuilt | B0 card | B0 rebuilt |
|---|---:|---:|---:|---:|
| Selected photons | 3,417 | 3,469 (+52, +1.52%) | 3,491 | 3,513 (+22, +0.63%) |
| Events with selected-count difference | - | 112 (81+, 31-) | - | 94 (57+, 37-) |
| Type-22 photons | 19,397 | 19,434 | 20,128 | 20,157 |
| Merged clusters | - | 38 | - | 30 |
| Unmatched input photons | - | 26 | - | 19 |
| Candidate pairs before mass window | 5,163 | 5,312 | 5,466 | 5,503 |
| Candidate pairs before hemisphere | 1,234 | 1,269 | 1,341 | 1,356 |
| Diphoton candidates `n_gg` | 931 | 951 | 941 | 959 |
| Events with a candidate | 853 | 872 | 868 | 882 |
| Candidate mass mean +/- std [GeV] | 5.3278 +/- 0.2769 | 5.3287 +/- 0.2741 | 5.2553 +/- 0.2610 | 5.2618 +/- 0.2679 |
| Candidate mass KS p | - | 0.90 | - | 0.50 |
| Relative energy residual KS p | - | 0.19 | - | 0.058 |
| Angular residual KS p | - | 0.46 | - | 0.46 |
| Relative energy residual mean diff (pull) | - | -5.96e-4 +/- 3.39e-4 (-1.76) | - | -8.34e-4 +/- 3.45e-4 (-2.42) |

The photon response and candidate mass distributions are statistically
consistent at the 1k level. Candidate-mass KS tests use the full 4-6.5 GeV
broad window; they are not a twin-peak resolution measurement.

### Where the selected-photon offset comes from

The rebuild is deliberately not efficiency-corrected and adds same-parent
pi0/eta photon siblings to the truth pool. The audit
(`docs/data/calo_container_closure_audit_20261217.json`,
`studies/calo_designs/audit_calo_container_closure.py`) decomposes the
offset on the same samples:

| Quantity | Bs | B0 |
|---|---:|---:|
| Input reco photons | 19,397 | 20,128 |
| Matched / unmatched reco photons | 19,371 / 26 | 20,109 / 19 |
| Linked truth photons in pool | 19,416 | 20,135 |
| pi0/eta sibling truth photons added | 59 | 59 |
| Sibling truth photons above 2 GeV | 11 | 8 |
| Total truth pool | 19,475 | 20,194 |
| Rebuilt selected photons | 3,469 | 3,513 |
| Linked-truth / sibling-only rebuilt selected | 3,459 / 10 | 3,505 / 8 |
| Card selected, truth-matched / no truth | 3,413 / 4 | 3,489 / 2 |
| Net rebuilt minus card selected | +52 | +22 |
| Expected 1% card-efficiency loss on rebuilt | 34.7 | 35.1 |

The main known contributions are: the card applies 99% photon efficiency
and the rebuild does not (~35 photons per sample); the rebuild includes
sibling-only selected clusters (+10 Bs, +8 B0); the rebuild drops unmatched
input photons that the card kept (card has 4/2 no-truth selected photons);
and independent smearing seeds/tower boundaries/threshold crossings supply
the remaining few-event difference. The residual energy mean shift
(-1.76 / -2.42 pull) is also within independent-seed expectations and is
not an energy-response bias. See:

- `docs/data/calo_container_closure_audit_20261217.json`
- `docs/data/calo_container_closure_bs2gg_20261217.json`
- `docs/data/calo_container_closure_bd2gg_20261217.json`
- `docs/data/calo_container_closure_twins_20261217.json`
- `studies/calo_designs/figures/calo_container_closure_twins_20261217.png`

### Reproduce

```bash
source external/FCCAnalyses/setup.sh
CALO_CONTAINER_CLOSURE_CONFIG="$PWD/config/calo_container_closure_bs2gg.json" \
  fccanalysis run analysis/studies/calo_container_closure_zbb.py \
  --files-list outputs/studies/bs2gammagamma_v5_smoke/stage0/bs2gammagamma_phsp/chunks/bs2gammagamma_phsp_nev1000_chunk0_IDEA_edm4hep.root \
  --output calo_container_closure_bs_1000.root --nevents 1000 --ncpus 4
CALO_CONTAINER_CLOSURE_CONFIG="$PWD/config/calo_container_closure_bd2gg.json" \
  fccanalysis run analysis/studies/calo_container_closure_zbb.py \
  --files-list outputs/studies/b2gammagamma_v5_calo_pilot/stage0/bd2gammagamma/chunks/bd2gammagamma_nev1000_chunk0_IDEA_edm4hep.root \
  --output calo_container_closure_bd_1000.root --nevents 1000 --ncpus 4

env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/calo_designs/check_calo_container_closure.py \
  --input outputs/analysis/studies/calo_container_closure_bs_1000.root \
  --config config/calo_container_closure_bs2gg.json \
  --out docs/data/calo_container_closure_bs2gg_20261217.json \
  --plot studies/calo_designs/figures/calo_container_closure_bs2gg_20261217.png
# repeat for bd file/config/output/plot
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/calo_designs/check_calo_container_closure_twins.py
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/calo_designs/audit_calo_container_closure.py
# multi-design candidates on the same 1k reference and card-injected events
CALO_CONTAINER_CLOSURE_CONFIG="$PWD/config/calo_container_multi_design_zbb.json" \
  fccanalysis run analysis/studies/calo_container_closure_zbb.py \
  --files-list /eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zbb_ecm91/events_000083138.root \
  --output calo_container_multi_zbb_1000.root --nevents 1000 --ncpus 4
CALO_CONTAINER_CLOSURE_CONFIG="$PWD/config/calo_container_multi_design_zbb.json" \
  fccanalysis run analysis/studies/calo_container_closure_zbb.py \
  --files-list outputs/studies/bs2gammagamma_v5_smoke/stage0/bs2gammagamma_phsp/chunks/bs2gammagamma_phsp_nev1000_chunk0_IDEA_edm4hep.root \
  --output calo_container_multi_bs_1000.root --nevents 1000 --ncpus 4
# repeat for the B0 reference, upstream IDEA and ALFA Bs pilots
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/calo_designs/compare_calo_container_designs.py
```

## 4. Same-event candidate building over the kept v3 layouts

`config/calo_container_multi_design_zbb.json` lists the kept layout:
reference `idea_delphes`, `idea_crystal`, `cld`, `allegro`, `grainita` and
idealised `best`. One `calo_container_closure_zbb.py` pass builds all six
candidate collections on the same events and writes one ntuple. The
comparison is in `docs/data/calo_container_multi_design_20261217.json`,
produced by `studies/calo_designs/compare_calo_container_designs.py`; the
figure is `studies/calo_designs/figures/calo_container_multi_design_20261217.png`.

On the 1k Bs and B0 -> gamma gamma reference samples (same events):

| Design | Bs selected | Bs n_gg | Bs half68 [MeV] | B0 selected | B0 n_gg | B0 half68 [MeV] |
|---|---:|---:|---:|---:|---:|---:|
| card `idea_delphes` (input) | 3,417 | 931 | 153.1 | 3,491 | 941 | 143.3 |
| rebuilt `idea_delphes` | 3,469 | 951 | 149.5 | 3,513 | 959 | 154.9 |
| `idea_crystal` | 3,462 | 944 | 45.6 | 3,510 | 954 | 45.3 |
| `cld` | 3,486 | 957 | 181.5 | 3,521 | 962 | 193.3 |
| `allegro` | 3,472 | 949 | 99.0 | 3,524 | 954 | 101.6 |
| `grainita` | 3,471 | 945 | 72.0 | 3,507 | 953 | 70.5 |
| `best` | 3,463 | 941 | 31.0 | 3,516 | 959 | 30.0 |

The Z->bb reference ntuple (same 1,000 central events) has 34 nominal
candidates and 32-37 candidates per design; its broad 4-6.5 GeV window is
not a resolution measurement. All six emulated designs are truth-rebuilt
on the same input events; only the reference `idea_delphes` columns are the
card output.

## 5. Comparison to actual card-injected samples

There are **no ALLEGRO or CLD Delphes cards** in the repository or central
configuration; those designs exist only as emulation rows. Card-injected
pilot samples exist for upstream IDEA (`idea_crystal`) and ALFA/GRAiNITA
(`grainita`), each 1k Bs -> gamma gamma events.

The first comparison used the v3 `idea_crystal` and `grainita` rows before the
exact card controls existed; that old mismatch is kept only as history:

| Card sample | Old v3 proxy | Old proxy selected | Old proxy result | Now: exact card row |
|---|---:|---:|---|---|
| upstream IDEA (`s3_new_idea`) | `idea_crystal` | 3,475 | 49.1 MeV half68 vs 49.1 card; isotropic approximation | `idea_upstream_card`: 3,455 selected (+0.35%), 939 n_gg (940 card), mass KS p = 0.93 |
| ALFA (`s4_new_alfa`) | `grainita` | 3,521 | 68.6 MeV vs 439.7 card; wrong threshold/acceptance/angular model | `alfa_card`: 13,940 selected (+0.27%), 1,550 n_gg (1,538 card), mass KS p = 0.43 |

The exact card rows in `config/calo_designs_card_closure.json` close the
photon response statistically on both 1k pilots (nominal is the card output;
rebuilt is the truth container; independent deterministic smearing seeds):

| Card | Selected card / rebuilt | Ratio | n_gg card / rebuilt | Mass KS p | Energy-residual KS p | Angular-residual KS p | Energy pull |
|---|---:|---:|---:|---:|---:|---:|---:|
| upstream IDEA | 3,443 / 3,455 | 1.0035 | 940 / 939 | 0.926 | 0.300 | 0.601 | +0.88 |
| ALFA | 13,902 / 13,940 | 1.0027 | 1,538 / 1,550 | 0.431 | 0.902 | 0.652 | -0.10 |

The remaining selected-count offsets (+12, +38) are within independent-seed,
efficiency, sibling-pool and unmatched-photon fluctuations; the energy and
angle response shapes agree. The rows use `ecal_min_significance = 2`,
`efficiency = 0.99`, `angular_model = 1/2`, geometry `2250/2500` and
`2200/2400`, and for ALFA `threshold_gev = 0.2`, `eta_max = 2.4`.

### Pointing and what is still not closed

**Photon pointing is not an EDM4hep photon four-momentum effect.** In Delphes
`SmearPhotonDirection`, `PhotonPointing` fills `PositionError` (sigma theta,
sigma phi, pointing sigma theta, pointing sigma phi) and `DecayPosition`
(pointing theta, phi, sigma E); it does not alter the photon momentum. The
emulator now rebuilds these quantities for `pointing_model` 1/2 and
`b2gammagamma_pointing.h` exposes them downstream. The official k4SimDelphes
mapping (commit `d1fdf5a`, `DelphesEDM4HepConverter::processClusters`) writes
`Cluster.iTheta/phi`, `Cluster.directionError` and `Cluster.position`; old
converter builds used for the existing pilots leave them zero, so card-mode
pointing returns `-999` until the converter is updated or the sample is
regenerated. Pointing is reconstructed relative to the local impact point and
true flight line; `gg_photon*_pointing_ip3d_mm/ipxy_mm` are line impact
parameters relative to the origin, not vertex-constrained discriminants.
`gg_mass_pointing` is a photon-energy-plus-pointing invariant mass; it is not
a fit constraint and does not use a PV.

Remaining limitations and minimum changes for stronger closure:

1. **Event-by-event identity** is not achievable with independent seeds. A
   distribution closure needs higher statistics (currently 1k) and, for exact
   random replay, shared Delphes RNG state.
2. **Unrelated shower overlaps** are not in the truth photon pool. A photon
   tower absorbing a neutral hadron or a charged track can fail `isPureEM`;
   reproducing that on central Z samples needs all stable truth particles and
   tower energy fractions, or a dedicated card sample.
3. **Sub-input-threshold photons on central Zbb (resolved 2026-12-18).** The
   central sample's `Photon` collection has a 2 GeV threshold. The emulator
   now defaults to `truth_pool="all"`: every final-state truth photon in the
   design acceptance enters the pool, so sub-threshold photons can seed or
   merge into a cluster. `truth_pool="linked"` restores the old
   linked-plus-sibling pool for reproducing the 2026-12-17 closure.
4. **Non-photon response** (tracking, vertexing, magnetic field, material
   conversions, PID, electron/brem) remains the input card. Full ALFA or
   upstream IDEA detector closure needs regenerated samples for those pieces;
   the photon container alone cannot supply them.
5. **No upper energy cut exists in the cards.** `energy_max_gev` is an
   optional analysis knob, default off; the card lower thresholds and
   `ECalMinSignificance` are the only energy acceptance cuts.

So: **yes for photon-response card closure on the two existing 1k pilots;
not yet a full event/detector closure or a self-contained ALFA/upstream IDEA
reprocessing of central Zbb.** The minimum self-contained central-Zbb recipe
is: (i) add all final-state truth photons to the pool for sub-threshold
designs, (ii) model unrelated tower overlaps/non-pure EM towers, and (iii)
keep the non-photon response fixed and label it as reference IDEA; full
detector card changes still require regenerated Zbb.

## 6. 2026-12-18 all-truth update

The emulator now defaults to `truth_pool="all"`; `truth_pool="linked"`
restores the 2026-12-17 behavior. The all-truth pool adds final-state truth
photons below the input card threshold and photons without an input reco
link, so the same fixed Stage-0 sample can serve the low-threshold ALFA and
GRAiNITA rows. Ntuples and JSONs were regenerated with the all-truth mode:

| Sample | Nominal selected | `idea_delphes` selected | Difference | Mass KS p |
|---|---:|---:|---:|---:|
| 1k Z->bb | 2,798 | 2,850 | +52 (+1.86%) | 0.993 |
| 1k Bs->gg | 3,417 | 3,475 | +58 (+1.70%) | 0.918 |
| 1k Bd->gg | 3,491 | 3,516 | +25 (+0.72%) | 0.514 |
| upstream IDEA card | 3,443 | 3,455 (exact row) | +12 (+0.35%) | 0.926 |
| ALFA card | 13,902 | 13,943 (exact row) | +41 (+0.29%) | 0.444 |

The +1-2% offset on the reference IDEA tower row is the known 99% photon
efficiency and unmatched input photon bookkeeping, not a new response
bias. Card-vs-rebuilt energy and angular residual KS tests remain
statistically consistent (all p > 0.05 except the previously documented small
checks; see the JSONs for the exact per-sample p-values). All-truth adds
roughly 200-450 MC photons in the 1k samples, mostly low-energy or unlinked
truth photons; the rebuilt selected count changes by at most a few tens.

Downstream wiring: `mva_features.attach(..., particles=...)` now accepts the
rebuilt scenario collection, and `b2gammagamma_reco.build_dataframe` forwards
`calo_particles_<design>` when `container_design` is set. Flavour tagging
still reads the input tracker/jet collections. Non-photon objects are copied
unchanged: neutral-hadron response, tracking, vertices, PID, material and
electron bremsstrahlung remain the reference card sample. Neutral-hadron
re-smearing is an explicit open gap; the neutral-veto studies therefore use
truth photons and are labelled truth-level.

New outputs:

- `docs/data/calo_container_multi_design_20261218.json`
- `docs/data/calo_container_closure_bs2gg_20261218.json`
- `docs/data/calo_container_closure_bd2gg_20261218.json`
- `docs/data/calo_container_closure_zbb_20261218.json`
- `docs/data/calo_container_closure_upstream_20261218.json`
- `docs/data/calo_container_closure_alfa_20261218.json`
- `config/calo_container_roots_alltruth_20261218.json`
- `studies/calo_designs/figures/calo_container_multi_design_20261218.png`

The `B0 -> pi0 pi0` rejection stress test is now reproducible from
`studies/calo_designs/gg_pi0pi0_rejection.py` into
`docs/data/gg_pi0pi0_rejection_20261218.json`; see
`docs/GG_B0_BS_GAMMAGAMMA_STUDY.md`.
