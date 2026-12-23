# Whole-event calorimeter emulation

Turns any EDM4hep event into the same event seen by another ECAL. All photons are rebuilt from the final-state MC
photons; everything else is copied. Works the same way on central winter2023 samples and on our own samples, because it
only needs `Particle`, `ReconstructedParticles`, `Photon`, `Electron` and `MCRecoAssociations`.

| File | Content |
|---|---|
| `calo_response.h` | geometry, resolutions, random numbers, measurement of one cluster |
| `calo_container.h` | photon pool, clustering, rebuilt event and truth links |
| `calo_container.py` | design tables, checks, RDataFrame columns (`load`, `attach`, `View`) |
| `validation/` | tests and comparisons |

## What can be emulated

| Yes, on any sample | No, needs a new Delphes sample |
|---|---|
| Energy resolution: stochastic, constant, noise | Tracker, vertexing, magnetic field, material, conversions |
| Photon direction: constant, energy dependent, card formulas, pointing | PID, electron response, bremsstrahlung |
| Granularity and π0/η merging: towers or distance | Neutral-hadron response |
| Photon threshold (also below 2 GeV), efficiency, acceptance up to the tracker/ECAL limit of the sample | Overlap of photons with hadron showers |

Results are emulated scenarios, never "a regenerated detector".

## Use

```python
from emulation import calo_container as calo          # analysis/ on sys.path
df, view = calo.attach(df, calo.load("config/calo_designs_v4.json", "idea_crystal"))
# build candidates from view.particles, view.photons, view.assoc_reco, view.assoc_mc
```
`calo.attach(df, None)` gives the view of the untouched event, so a chain written once runs on every scenario.

**Add a design:** add a row to a design table. Allowed keys, defaults and ranges are in `FIELDS` (`calo_container.py`);
an unknown key is an error. Record the source of each number in `note`. Renaming a design changes its random numbers.

**Tables:** `config/calo_designs_v4.json` is a candidate until PI review 1 (`docs/CALO_V4_REVIEW.md`). v1-v3 are frozen.
`config/calo_designs_card_closure.json` holds the exact upstream IDEA and ALFA cards, for closure tests.

**Random numbers** are seeded from the event's own MC photons, so they do not depend on threads, chunks or file paths.

## Tests

```bash
myenv/run python -m pytest -q analysis/emulation/validation/test_designs.py
analysis/emulation/validation/run_tests.sh root://eoslhcb.cern.ch//eos/.../sample_edm4hep.root   # physics rules, old = new engine, threads
analysis/emulation/validation/run_chains.sh CODE_DIR OUT_DIR                                     # four Stage 1 chains, 1k events
myenv/run python analysis/emulation/validation/compare_outputs.py REF_DIR NEW_DIR                # branch-by-branch
```

## Frozen predecessors

`analysis/studies/calo_emulation.h`, `calo_designs.py` (candidate level) and `calo_container_emulation.{h,py}` stay to
reproduce earlier results. Do not extend them.
