# B+ -> l+ nu gamma: reconstructed-signal detector-response closure (2026-12-13)

## Question

Does the named ECAL response change the reconstructed charged-signal
acceptance or the selected corrected-mass/photon-energy shape enough to rank
the calorimeter designs?

## Inputs and exact comparison

- 853 independent forced signal events with generator-level E_gamma* > 1 GeV:
  429 electron and 424 muon.
- Nominal reconstructed candidates from the frozen 500 MeV selection and the
  `corrected_mass500_v4` BDT.
- The same candidates are used in every design. Photon energy and direction
  are smeared with the named parameters in `config/calo_designs_v3.json`.
- Photon-dependent BDT inputs are recomputed: photon energy, lepton
  separation, visible and corrected mass, hybrid B-solution count and
  rest-frame photon energies, hemisphere and event missing energy.
  The neutral-partner distance and photon reconstruction efficiency are held
  at nominal.
- Selection: highest-scoring candidate passing the 500 MeV neutral veto and
  the frozen BDT threshold, matching the frozen template selection. The loose
  `pass_all` chain is not required for the BDT-selected number.
- 20 paired toys; seed 20261213.

## Results

| Design | Loose baseline | BDT selected | Tight BDT + mass | m_corr half-68 [GeV] | E_gamma* half-68 [MeV] |
|---|---:|---:|---:|---:|---:|
| IDEA towers | 25.78% | 25.15% | 5.88% | 2.812 | 319 |
| IDEA crystal | 25.88% | 25.18% | 6.10% | 2.834 | 312 |
| CLD Si-W | 25.69% | 25.11% | 6.06% | 2.838 | 319 |
| ALLEGRO | 26.03% | 25.17% | 6.06% | 2.819 | 314 |
| GRAiNITA | 25.84% | 25.18% | 6.10% | 2.826 | 311 |
| idealised best | 25.77% | 25.18% | 6.11% | 2.836 | 311 |

The zero-response identity gives 26.03% loose, 25.21% BDT and 6.10% tight
acceptance. The nominal-response values differ by less than the toy spread.

## Finding

- The reconstructed BDT signal acceptance is essentially design-independent:
  25.1-25.2%. The tight (4.8-5.6 GeV) acceptance is 5.9-6.1%.
- The selected E_gamma* width changes by only about 8 MeV (311-319 MeV), and
  the selected corrected-mass half-68 by about 26 MeV (2.81-2.84 GeV).
- The charged-signal response does **not** establish a design ranking. The
  design discriminator remains the resolved-neutral veto acceptance in the
  truth-level paired scan, where the pi0 window spans 82.5-99.9%.
- This is a response closure on nominal reconstructed candidates, not a new
  Delphes sample. It does not model photon efficiency, shower merging,
  neutral-partner reconstruction or a full per-design reconstruction, and it
  uses the nominal neutral-partner distance in the BDT.

## Next step

Repeat the candidate construction on per-design reconstructed neutral
partners, then propagate the resulting veto acceptance and signal shapes into
the rate fit. Until that exists, do not use this closure as a design ranking.

## Reproduction

```bash
myenv/bin/python studies/bplus_lnugamma/detector_reco_response.py \
  --signal e outputs/studies/bplus_lnugamma/corrected_mass500_v4/independent/bplus2enugamma_phsp \
  --signal mu outputs/studies/bplus_lnugamma/corrected_mass500_v4/independent/bplus2munugamma_phsp \
  --truth outputs/studies/bplus_lnugamma_phsp_veto500_validation/truth/kinematics_table.csv \
  --toys 20 --seed 20261213 \
  --out docs/data/bplus_lnugamma_reco_detector_20261213.json \
  --figure docs/data/bplus_lnugamma_reco_detector_20261213.png
```

Frozen outputs:
`docs/data/bplus_lnugamma_reco_detector_20261213.json`,
`docs/data/bplus_lnugamma_reco_detector_20261213.png`.
Tests: `studies/bplus_lnugamma/test_detector_reco_response.py`.
