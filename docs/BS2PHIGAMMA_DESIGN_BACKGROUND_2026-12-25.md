# Bs→φγ: background per calorimeter design

2026-12-25. For the PI. Follows [BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md](BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md).

## Question

How much does the background under the Bs peak change with the calorimeter, with the same frozen BDT?

## Answer

- **From CLD to the best case, σ(S) with background improves from about 0.0043 to 0.0026.** A factor 1.3 comes from the better decay time (already in the background-free projection) and a factor 1.2 from less background, through the narrower mass window.
- **The BDT itself hardly cares about the design.** It leaves 83 to 98 of 10 million events in the emulated designs and 103 in the reference, mostly the same events.
- **B⁰→K*⁰γ stays under the Bs peak in every design.** Taking the pion for a kaon moves it up from 5.28 to about 5.35 GeV. Mass resolution does not remove it; kaon identification or a tighter φ window does.
- With perfect kaon identification the designs differ less: 0.0032 for CLD, 0.0022 for the best case.

## Measured: 10 million Z→bb̄ events per design

Study `bs2phigamma_v7_zbb_designs_20261224`, 600 jobs, all done, 10,000,000 events processed in each design. The same events as the reference. BDT without decay length plus event shape, cut at 90% signal (reference). Window: ±2.5 mass half-widths of each design.

| Design | Mass window | Kept by the preselection | Left after the BDT | in the window | of which K*⁰γ | σ(S) grows by |
|---|---|---|---|---|---|---|
| CLD | ±255 MeV | 61,804 | 94 | 21 | 7 | 1.47 (1.39–1.55) |
| reference | ±222 MeV | 66,467 | 103 | 19 | 7 | 1.43 (1.35–1.50) |
| reference, emulated | ±224 MeV | 65,570 | 98 | 18 | 7 | 1.42 (1.34–1.49) |
| ALLEGRO | ±135 MeV | 61,379 | 83 | 18 | 8 | 1.41 (1.34–1.48) |
| GRAiNITA | ±107 MeV | 61,489 | 84 | 13 | 7 | 1.33 (1.26–1.39) |
| crystal | ±63 MeV | 61,206 | 85 | 8 | 6 | 1.24 (1.18–1.29) |
| best case | ±45 MeV | 61,053 | 85 | 7 | 6 | 1.21 (1.15–1.26) |

The range is the statistical error of the background count. These counts are small; the next table is more precise.

## Estimate from the full sample

The 439-million-event result of the reference, carried over to each design. The smooth background is scaled with the window width and with the BDT rejection measured above (0.85 to 0.99 of the reference). K*⁰γ is scaled with its events in the window (6 to 8, against 7 in the reference, so ±15% or more).

| Design | σ(S), no background | growth, BDT only | growth, φ ±10 MeV | growth, perfect kaon ID | σ(S), BDT only | σ(S), φ ±10 MeV | σ(S), kaon ID |
|---|---|---|---|---|---|---|---|
| CLD | 0.0028 | 1.54 | 1.36 | 1.17 | **0.0043** | 0.0038 | 0.0032 |
| reference | 0.0023 | 1.52 | 1.35 | 1.16 | **0.0035** | 0.0031 | 0.0027 |
| reference, emulated | 0.0023 | 1.52 | 1.35 | 1.16 | **0.0034** | 0.0030 | 0.0026 |
| ALLEGRO | 0.0024 | 1.39 | 1.26 | 1.11 | **0.0033** | 0.0030 | 0.0027 |
| GRAiNITA | 0.0023 | 1.35 | 1.24 | 1.10 | **0.0030** | 0.0028 | 0.0025 |
| crystal | 0.0021 | 1.28 | 1.20 | 1.08 | **0.0027** | 0.0026 | 0.0023 |
| best case | 0.0021 | 1.25 | 1.18 | 1.08 | **0.0026** | 0.0024 | 0.0022 |

The two tables agree within the errors. σ(S) without background is from the [projection of 23 December](BS2PHIGAMMA_CP_PROJECTION_2026-12-23.md) (23.6% tagging power, 6×10¹² Z).

## Meaning for the calorimeter choice

Every design stays below the goal of 0.01 for S, and all are far below the theory uncertainty of about 0.03. **S in φγ is a cross-check, not an argument, for the choice of calorimeter.**

## Limits

- Counting only: no mass fit, and the background is assumed not to oscillate.
- The BDT is not retrained per design. That needs the 100,000 signal decays in each design (not run).
- Kaon identification is perfect here; the central sample has about 2.4 times too much B⁰→K*⁰γ.
- The estimate assumes a smooth background that is linear across the window.
- Z→cc̄ and light quarks are not included.

## Reproduce

```
python studies/phigamma/apply_phigamma_bdt.py --files LIST --keep 0 --out DIR/<design>.npz
python studies/phigamma/design_background.py --scores DIR --signal SIGNAL_DIR --out docs/data/bs2phigamma_design_background_20261225.json
```

Scores on EOS: `calo_designs/studies/bs2phigamma_v7_zbb_designs_20261224/bdt_v1_scores/`.
