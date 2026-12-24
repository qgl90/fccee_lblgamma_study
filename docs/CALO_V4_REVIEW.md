# PI review 1: calorimeter design table v3 or v4

2026-12-23. **PI decision (2026-12-23): v4 is the standard for new work**, and all decay chains move to the whole-event engine. v3 stays frozen as the source of the published numbers.

## Question

Should new studies use `config/calo_designs_v4.json` instead of v3?

## What differs

Energy resolutions, angular terms and merging distances of the ten designs are the same. v4 changes three things:

| | v3 | v4 |
|---|---|---|
| Photon efficiency | 100% | 99%, as in the Delphes card |
| Smeared photon direction | true flight direction | line from the origin to the ECAL impact point, as Delphes does |
| Energy significance cut | none | 2, as in the card |

The direction matters because B hadrons fly before decaying: a calorimeter without pointing sees only the impact point.

## Comparison

`analysis/emulation/validation/compare_tables.py`, whole-event emulation, first 1,000 events of each of five samples (Bs→γγ, K*γ, Λb→Λγ, μμγ signal, central Z→bb̄). Every design uses the same events. Same event-content random seed for v3 and v4.
Numbers: `docs/data/calo_v4_review_20261223.json`.

**Selected photons (≥ 2 GeV), five samples together, IDEA design**

| Delphes | v3 | v4 |
|---|---|---|
| 13,996 | 14,201 (+1.5%) | 14,060 (+0.5%) |

**Angle between measured and true photon direction, displaced photons, Bs→γγ (median, mrad)**

| Design | v3 | v4 |
|---|---|---|
| Delphes itself | 7.82 | 7.82 |
| IDEA | 7.50 | 7.63 |
| crystal | 0.35 | 0.45 |
| CLD | 0.89 | 0.98 |
| ALLEGRO | 0.94 | 1.01 |
| GRAiNITA | 0.40 | 0.50 |
| best | 0.37 | 0.47 |

**B mass resolution (half of the central 68%, MeV)**

| Design | γγ v3 → v4 | K*γ v3 → v4 | Λγ v3 → v4 | μμγ v3 → v4 |
|---|---|---|---|---|
| Delphes itself | 112.9 ± 5.1 | 83.7 ± 3.8 | 82.9 ± 3.1 | 57.4 ± 2.8 |
| IDEA | 115.9 → 116.1 | 81.2 → 83.0 | 82.2 → 81.3 | 56.3 → 56.9 |
| crystal | 35.1 → 35.4 | 24.5 → 24.9 | 28.1 → 28.6 | 19.3 → 19.4 |
| CLD | 154.5 → 152.8 | 108.2 → 108.2 | 107.1 → 107.6 | 84.4 → 84.6 |
| ALLEGRO | 81.1 → 80.4 | 51.7 → 51.8 | 55.8 → 56.4 | 42.5 → 42.3 |
| GRAiNITA | 57.8 → 58.6 | 42.3 → 42.5 | 43.8 → 42.8 | 28.1 → 28.4 |
| best | 24.0 → 24.0 | 16.5 → 16.8 | 18.6 → 19.0 | 12.9 → 13.3 |

Statistical errors are 2–4 MeV for the wide designs and 0.4–1 MeV for the narrow ones.

## Observed effect

- v4 is closer to Delphes in photon count.
- With fine angular resolution (crystal, GRAiNITA, best), the direction error of displaced photons is 23–30% larger in v4 than in v3.
- No mass resolution changes by more than its statistical error. Published v3 mass widths are therefore not called into question at this precision.

## Limitations

- 1,000 events per sample: mass changes below about 3% cannot be seen.
- Mass uses the true tracks and matched photons, not the full reconstruction chain. BDT inputs and vetoes were not compared.
- v3 here is the v3 table run in the whole-event emulation. The published v3 numbers used the older per-candidate emulation.
- Exact card rows were not rerun against the upstream IDEA and ALFA pilots. The new engine gives bit-identical photons to the old one for both rows (`test_engine.py`, 1,000 events), so the earlier 0.3% agreement carries over.
- Tracker, vertexing and PID stay those of the reference detector.

## Proposal

Use v4 for all new work, keep v3 frozen, and do not rerun published v3 results for this reason alone.
