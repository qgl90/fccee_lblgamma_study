# Whole-event calorimeter emulation

Turns any EDM4hep event into the same event seen by another ECAL. All photons are rebuilt from the final-state MC
photons; everything else is copied. Works the same way on central winter2023 samples and on our own samples, because it
only needs `Particle`, `ReconstructedParticles`, `Photon`, `Electron` and `MCRecoAssociations`.

| File | Content |
|---|---|
| `calo_response.h` | geometry, resolutions, random numbers, measurement of one cluster |
| `calo_container.h` | photon pool, clustering, rebuilt event and truth links |
| `calo_container.py` | design tables, checks, RDataFrame columns (`load`, `attach`, `View`) |
| `stage1.py` | detector scenario of one Stage 1 job, used by every decay chain |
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

**In the decay chains** the scenario comes from the reco config (`config/*_reco_v6*.json`) or the environment, one design
per job. The settings are listed at the top of `stage1.py`. A chain without `calo_design` runs on the untouched event.
```bash
CALO_DESIGN=idea_crystal ...      # any chain with a v6 config
```
```yaml
stage1:                           # study file: one job and one output directory <sample>__<design> per design
  reco_config: config/bkstgamma_reco_v6.json
  calo_design: [delphes, idea_crystal, cld]
```
Flavour tagging reads the emulated event (PI decision 2026-12-23); `flavour_tag_input: delphes` goes back to the original
one. **BDTs trained before that date used the original tags: recheck them before applying them to emulated samples.** The emulated reference
closes on Delphes: K*γ, other jet, B score > 0.5 in 93.6% (Delphes) and 93.1% (emulated) of matched candidates.
Outputs made with `emulated` before 2026-12-23 are wrong: rebuilt photons then pointed to the first track of the event.

**Add a design:** add a row to a design table. Allowed keys, defaults and ranges are in `FIELDS` (`calo_container.py`);
an unknown key is an error. Record the source of each number in `note`. Renaming a design changes its random numbers.

**Tables:** `config/calo_designs_v4.json` is the standard (PI decision 2026-12-23, `docs/CALO_V4_REVIEW.md`). v1-v3 are frozen.
`config/calo_designs_card_closure.json` holds the exact upstream IDEA and ALFA cards, for closure tests.

**Random numbers** are seeded from the event's own MC photons, so they do not depend on threads, chunks or file paths.

## Tests

```bash
myenv/run python -m pytest -q analysis/emulation/validation/test_designs.py analysis/emulation/validation/test_stage1.py
analysis/emulation/validation/run_tests.sh root://eoslhcb.cern.ch//eos/.../sample_edm4hep.root   # physics rules, old = new engine, threads
analysis/emulation/validation/run_chains.sh CODE_DIR OUT_DIR                                     # four Stage 1 chains, 1k events
myenv/run python analysis/emulation/validation/compare_outputs.py REF_DIR NEW_DIR                # branch-by-branch
```

## Frozen predecessors

`analysis/studies/calo_emulation.h`, `calo_designs.py` (candidate level) and `calo_container_emulation.{h,py}` stay to
reproduce earlier results. Do not extend them.
