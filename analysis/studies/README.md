# Delphes charged-particle and photon response

For the analysis-wide review gates and detector-scenario protocol, see
[`docs/ANALYSIS_WORKFLOW.md`](../../docs/ANALYSIS_WORKFLOW.md).

`resolutions.py` reads every event in the local Λb → Λγ EDM4hep file. It makes no Λb decay selection, so tracks and photons from the rest of each event are included.

## Run

From the repository root, in a fresh shell:

```bash
source external/FCCAnalyses/setup.sh
fccanalysis run analysis/studies/resolutions.py \
  --files-list outputs/delphes/Lb2LambdaGamma_nev500000_IDEA_edm4hep.root \
  --output Lb2LambdaGamma_resolutions.root --ncpus 4
```

The analysis script sets `outputDir = "outputs/analysis/studies"`, so `--output` is just a file name. The result is `outputs/analysis/studies/Lb2LambdaGamma_resolutions.root`. Add `--nevents 100` for a quick trial and use another output name. This requires the pinned local FCCAnalyses `pre-edm4hep1` build described in the root README.

## What is stored

The output has an `events` tree with one row per input event. `event_entry` identifies the input entry. The `track_*` and `gamma_*` branches are vectors, with one element per stable generated charged particle or photon, respectively. They include all generated candidates, even when no reconstruction match exists.

| Branches | Meaning |
| --- | --- |
| `track_truth_p`, `track_truth_pt`, `track_truth_eta`, `track_pdg`, `track_truth_charge`, `track_truth_rxy` | Generated charged-particle kinematics, identity, and production radius from detector origin in mm |
| `track_reco_p`, `track_reco_pt`, `track_reco_eta`, `track_reco_charge` | Matched charged reconstructed-particle kinematics |
| `track_dp_rel`, `track_dpt_rel` | `(p_reco − p_true)/p_true`, `(pT_reco − pT_true)/pT_true` |
| `track_dqoverpt` | `q_reco/pT_reco − q_true/pT_true`, in `1/GeV` |
| `gamma_truth_e`, `gamma_truth_pt`, `gamma_truth_eta`, `gamma_truth_phi` | Generated photon kinematics |
| `gamma_reco_e`, `gamma_reco_pt`, `gamma_reco_eta`, `gamma_reco_phi` | Matched reconstructed photon kinematics |
| `gamma_dE_rel` | `(E_reco − E_true)/E_true` |
| `gamma_signal` | Stable direct photon from a `|PDG|=5122` parent with a direct `|PDG|=3122` daughter; includes charge conjugates |
| `*_mc_index`, `*_reco_index`, `*_n_links`, `*_matched` | Truth/reco association diagnostics; a unique link sets `matched = 1` |
| `gamma_selected` | The matched photon is also in the card's `PhotonEfficiency/photons` collection |
| `n_reco_track_candidates`, `n_reco_photon_candidates`, `n_selected_photons` | Event-level reconstructed candidate counts |

Missing or ambiguous matches have `reco_index = -1`, `matched = 0`, and `-999` for reco/residual floats. Use `matched == 1` when plotting response. `n_links > 1` exposes ambiguous truth links rather than selecting one arbitrarily.

The ROOT residual branches are stored as dimensionless fractions. The standalone plotting scripts multiply relative residuals by 100 before fitting, and report their Gaussian widths in percent. `track_dqoverpt` remains in `1/GeV`.

The matching uses the EDM4hep `MCRecoAssociations` collection. A track candidate is a charged `ReconstructedParticle` with a track relation; a photon candidate is a neutral `ReconstructedParticle` with type 22. `Photon#0` points to the photons that passed the IDEA card's `PhotonEfficiency` module. The card sets charged tracking efficiency to zero for `pT < 0.1 GeV` or `|eta| > 2.56`, and photon selection to zero for `E < 2 GeV` or `|eta| > 3.0`. The selected-photon flag therefore has a different denominator from raw reconstructed photon matching.

For photons within `|eta| ≤ 3`, the card's ECAL energy-smearing term is `sqrt((0.005 E)^2 + (0.03 sqrt(E))^2 + 0.002^2)` with `E` in GeV. The actual `gamma_dE_rel` distribution can also reflect clustering and matching, so compare its width in truth-energy and `eta` bins rather than expecting this term alone to describe every candidate.

The ECAL reference in the plots is `100 * sigma_E / E` in percent. The barrel (`|eta| <= 0.88`) and endcap (`0.88 < |eta| <= 3`) use the same formula. The card cites [Lucchini et al., arXiv:2008.00338](https://arxiv.org/abs/2008.00338), Eq. 4.1. Charged momentum has no equivalent single formula in this card: `TrackCovariance TrackSmearing` uses its geometry, material, hit resolutions, a 2 T field, and a six-hit minimum. The card's 100% in-acceptance charged tracking efficiency is an input gate; observed MC-to-reco match fractions include propagation, finite geometry, and association.

This measures the final charged reconstructed-particle and photon response after the card's tracking and calorimeter chain. The EDM4hep file does not expose the raw Delphes `TrackSmearing/tracks` collection as a standalone `Track` collection, so the charged residual includes subsequent energy-flow handling. Bin the residuals against truth momentum and `eta` for the resolution study; keep efficiency and response comparisons separate.

The standalone uproot/awkward plotting code and its 200,000-pair workflow are in [studies/resolutions/README.md](../../studies/resolutions/README.md).

## Displaced V0 daughter study

`displaced_daughters.py` produces one vector entry for each stable direct proton or pion daughter of a generated Lambda0, or each stable direct pion daughter of a generated K0S. It records MC parent identity, true production vertex `(x, y, z, Rxy)` in millimetres, kinematics, the charged track match flag, and momentum residuals. Use `--nevents 10` for the native small run; see the [standalone plotting instructions](../../studies/resolutions/README.md#displaced-lambda0-and-k0s-daughters) for complete commands and output definitions.

## Truth-based full ECAL-container emulation

`calo_container_emulation.h` rebuilds the complete ECAL neutral collection
from final-state MC photons instead of smearing one candidate. The Python
helper `calo_container_emulation.py` exposes the Define-chain entry point:

```python
import calo_container_emulation as cce
df = cce.attach(df, designs, prefix="calo", eta_max=3.0)
```

Per design it creates `calo_particles_<name>`, `calo_photons_<name>`,
`calo_assoc_reco_<name>`, `calo_assoc_mc_<name>` and diagnostic counters
(`calo_n_mc_photons_<name>`, `calo_n_clusters_<name>`, `calo_n_selected_<name>`,
`calo_n_merged_<name>`, ...). Non-photon reconstructed particles are copied
with their association pairs; photon entries are removed and regenerated from
the truth pool. The pool contains photons linked to an input reco photon plus
final-state photon siblings of a linked pi0/eta parent, so each design can
resolve or re-merge pi0/eta showers. The deterministic seed is
`(event_entry, seed MC photon, design tag)`. `calo_emulation.h` is reused for
the energy/angular response, tower/impact clustering and threshold.

`calo_designs.attach` (per-candidate smearing) remains the default for the
legacy outputs. For a whole rebuilt collection, downstream modules use
`cce.columns(name)`. In the B->gamma gamma chain,
`b2gammagamma_reco.build_dataframe(..., container_design=name)` accepts the
emulated columns; `calo_container_emulation.attach` must run first.
Candidate-level `calo_designs` is rejected in `container_design` mode;
`mva_features` is supported, using the rebuilt particles for isolation and
hemisphere features and the raw tracker/jets/PV for flavour tagging. The
module is intentionally limited: it does not rebuild tracking, vertices,
conversions, neutral-hadron response or detector reconstruction efficiencies.

### B2gg Stage-1 v6 and rectangular preselection

For a clean B->gamma gamma Stage-1 rerun, use
`config/bd2gammagamma_reco_v6_container.json` (B0) or
`config/b2gammagamma_reco_v6_container.json` (Bs), select one frozen design
with `GG_CONTAINER_DESIGN`, and run
`analysis/studies/analysis_preselection_b2gammagamma.py`. The path rebuilds
`ReconstructedParticles_<design>`, builds candidates/features from it, and
writes `gg_container_design_id` plus the aligned truth-blind
`gg_presel_pass` mask. It preserves unselected candidates in retained events;
downstream training/fits select `gg_presel_pass == 1`. The six frozen layouts
and exact cut definition are in `config/gg_calo_designs_frozen_20261218.json`,
`config/gg_preselection_v1.json` and
`docs/GG_STAGE1_PRESELECTION_REVIEW_2026-12-18.md`. Bounded 1k validation is
recorded in `docs/data/gg_stage1_v6_validation_20261218.json`; the existing
frozen 2026-12-12 samples are not modified.

### Bounded closure on central Z->bb

`config/calo_container_closure_zbb.json` fixes the first closure on 1,000
central winter2023 IDEA Z->bb events with the reference `idea_delphes` design.
The analysis module `calo_container_closure_zbb.py` keeps both the nominal
Delphes photons and the rebuilt container in the same event:

```bash
source external/FCCAnalyses/setup.sh
fccanalysis run analysis/studies/calo_container_closure_zbb.py \
  --files-list /eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zbb_ecm91/events_000083138.root \
  --output calo_container_closure_zbb_1000.root --nevents 1000 --ncpus 4

env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/calo_designs/check_calo_container_closure.py \
  --input outputs/analysis/studies/calo_container_closure_zbb_1000.root
```

Observed 1k closure: nominal/rebuilt selected photons 2,798/2,847 (+1.75%,
125 events with a count difference), type-22 photons 23,473/23,538, merged
clusters 49, unmatched input photons 23; candidate mass KS p = 0.99, energy
residual KS p = 0.76, angular residual KS p = 0.26. Candidate statistics are
limited (27 events with a diphoton candidate in both branches); the response
closure is dominated by ~2.8k selected photons. Full numbers:
`docs/data/calo_container_closure_zbb_20261217.json`; figure:
`studies/calo_designs/figures/calo_container_closure_zbb_20261217.png`.

### Scenario-suffixed containers and electron indices

`cce.attach` now defines both the short `calo_*_<name>` columns and explicit
scenario names, and defines `ElectronIndices` from `Electron#0.index` (or an
empty vector when an input has no electron collection):

| Raw EDM4hep input | Scenario output |
|---|---|
| `ReconstructedParticles` | `ReconstructedParticles_<name>` (`calo_particles_<name>`) |
| `Photon#0.index` | `SelectedPhotons_<name>` (`calo_photons_<name>`) |
| `Electron#0.index` | `Electrons_<name>` (`calo_electrons_<name>`) |
| `MCRecoAssociations#0.index` | `AssocReco_<name>` (`calo_assoc_reco_<name>`) |
| `MCRecoAssociations#1.index` | `AssocMC_<name>` (`calo_assoc_mc_<name>`) |
| emulated pointing arrays | `calo_pointing_<field>_<name>` (aligned with `ReconstructedParticles_<name>`) |
| `Particle`, `Particle#0/1.index` | unchanged shared truth |

The rebuilt photon collection keeps non-photon card particles, remaps their
association pairs and remaps electron indices; it does **not** re-smear
electrons, rebuild tracking/vertices, or replace the raw `EFlowPhoton`,
`Photon#0` or `Electron#0` card collections. `b2gammagamma_reco.py` reads the
scenario aliases when `container_design` is set. Per-design `eta_max` is
supported; `threshold_gev` remains the low-energy selection threshold.
Photon pointing is rebuilt for `pointing_model` 1/2 and exposed per B -> gamma
gamma candidate by `b2gammagamma_pointing.h` (`gg_mass_pointing`,
per-photon pointing direction/sigma and pointing-vs-reco/IP diagnostics);
card samples need the official k4SimDelphes Cluster pointing mapping.
Technical details and limitations:
`docs/CALO_CONTAINER_EMULATION_2026-12-17.md`.

### Twin-peak closure: Bs/B0 -> gamma gamma

The same module was run on the 1k DELPHES IDEA card samples (same
`idea_delphes` scenario) with:

```bash
source external/FCCAnalyses/setup.sh
CALO_CONTAINER_CLOSURE_CONFIG="$PWD/config/calo_container_closure_bs2gg.json" \
  fccanalysis run analysis/studies/calo_container_closure_zbb.py \
  --files-list outputs/studies/bs2gammagamma_v5_smoke/stage0/bs2gammagamma_phsp/chunks/bs2gammagamma_phsp_nev1000_chunk0_IDEA_edm4hep.root \
  --output calo_container_closure_bs_1000.root --nevents 1000 --ncpus 4
# same with config/calo_container_closure_bd2gg.json and the Bd 1k file
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/calo_designs/check_calo_container_closure_twins.py
```

Results: Bs selected photons 3,417 (card) vs 3,469 (rebuilt), energy
residual KS p = 0.19, angular KS p = 0.46, candidate mass KS p = 0.90; Bd
3,491 vs 3,513, energy KS p = 0.058, angular KS p = 0.46, mass KS p = 0.50.
Full JSON: `docs/data/calo_container_closure_twins_20261217.json`; figure:
`studies/calo_designs/figures/calo_container_closure_twins_20261217.png`.
