# B+ -> l+ nu gamma: paired ECAL response scan (2026-12-13)

## Question

Does the calorimeter design change the B+ -> l+ nu gamma corrected-mass
resolution, or does it only change the photon resolution and the resolved
pi0/eta veto acceptance?

## Inputs and method

- Signal: 853 independent phase-space decays after the generator-level
  `E_gamma* > 1 GeV` fiducial cut (429 electron, 424 muon). The same truth
  events are used in every design.
- Lepton, signed reconstructed thrust axis and true B rest frame are fixed.
  Only the photon energy and direction are smeared, using the named design
  parameters in `config/calo_designs_v3.json`.
- Neutral windows: 4,439 resolved truth pi0 -> gamma gamma pairs and 358
  eta -> gamma gamma pairs. The denominator is the number of truth pairs
  already inside the mass window, so non-meson pairings do not dilute the
  acceptance.
- 100 toys per design; seed 20261213. The scan is truth-level: no shower
  merging, reconstruction efficiency, material model, 500 MeV partner
  requirement or BDT retraining.

## Results

| Design | sigma(E_gamma*) [MeV] | fiducial efficiency [%] | m_corr half-68 [GeV] | pi0 window [%] | eta window [%] |
|---|---:|---:|---:|---:|---:|
| IDEA Delphes | 58.7 | 99.4 | 3.44 | 96.5 | 84.3 |
| IDEA crystal | 21.3 | 99.7 | 3.44 | 99.7 | 98.3 |
| CLD Si-W | 91.5 | 98.7 | 3.43 | 82.5 | 61.9 |
| ALLEGRO | 47.8 | 99.3 | 3.43 | 95.8 | 83.8 |
| GRAiNITA | 30.9 | 99.7 | 3.43 | 100.0 | 99.8 |
| idealised best | 14.0 | 99.8 | 3.44 | 99.9 | 99.8 |

The truth-level corrected mass has median 5.85 GeV and half-68 width
3.42 GeV, so the smeared width is already dominated by the unmeasured
neutrino and the thrust-direction estimate.

## Finding

- The corrected-mass width is 3.43-3.44 GeV in every design. ECAL energy
  resolution is not the limiting factor for this observable.
- The design differences are in the photon rest-frame energy resolution
  (14-92 MeV) and in the resolved neutral-pair acceptance (82.5-99.9% for
  pi0, 62-99.8% for eta).
- CLD is lowest; IDEA crystal, GRAiNITA and the idealised best are highest;
  IDEA towers and ALLEGRO are intermediate.
- This is a resolution/merging benchmark, not a full detector ranking or a
  sensitivity fit. The truth-level windows overstate a real tag because
  merged pi0 showers and the 500 MeV partner requirement are not applied.

## Next step

Repeat the same paired scan after the full reconstruction and 500 MeV tag,
then use the signal and neutral-control templates in the rate fit. The
observable that discriminates designs is the veto acceptance and the
photon spectrum, not the broad corrected-mass width.

## Provenance

- Script: `studies/bplus_lnugamma/calorimeter_resolution_scan.py`
- Frozen JSON: `docs/data/bplus_lnugamma_calo_scan_20261213.json`
- Figure: `docs/data/bplus_lnugamma_calo_scan_20261213.png`
- Design table: `config/calo_designs_v3.json`
- Published page: `bplus_lnugamma.html#detector-sensitivity`

Command (output paths as run):

```bash
myenv/bin/python studies/bplus_lnugamma/calorimeter_resolution_scan.py \
  --kinematics outputs/studies/bplus_lnugamma_phsp_veto500_validation/truth/kinematics_table.csv \
  --events outputs/studies/bplus_lnugamma/corrected_mass500_v4/independent/bplus2enugamma_phsp/events.csv \
           outputs/studies/bplus_lnugamma/corrected_mass500_v4/independent/bplus2munugamma_phsp/events.csv \
  --pi0 outputs/studies/bplus_lnugamma_neutral_controls_pilot/stage0/bplus2pi0lnu/chunks/bplus2pi0lnu_nev500_chunk0_IDEA_edm4hep.root \
  --eta outputs/studies/bplus_lnugamma_neutral_controls_pilot/stage0/bplus2etalnu/chunks/bplus2etalnu_nev500_chunk0_IDEA_edm4hep.root \
  --toys 100 \
  --out outputs/studies/bplus_lnugamma/calo_resolution_scan_20261213/scan.json \
  --figure outputs/studies/bplus_lnugamma/calo_resolution_scan_20261213/scan.png
```
