# Bs→φγ: decay-time resolution, first look

2026-12-23. For the PI. Pilot with 1,000 generated decays. No existing result is changed.

## Question

Can FCC-ee do with Bs→φγ what B0→K*0(K_Sπ0)γ does for the B0: a time-dependent test of the photon polarisation (C7, C7′)?
S and C sit on the fast Bs oscillation, so everything depends on the decay-time resolution σ_t. Is it set by the vertex or by the calorimeter?

## Answer

1. **With the usual method the vertex limits σ_t, not the calorimeter:** 83 fs, of which 82 fs from the φ→K⁺K⁻ vertex. All designs are alike and keep only 34–38% of the oscillation amplitude. CEPC finds 76 fs (40%) in full simulation with a similar vertex-only method [arXiv:2512.23992].
2. **Using the B flight direction changes this.** The B must fly from the primary vertex along the measured K⁺K⁻γ momentum. Adding this constraint gives 29 fs for the reference and keeps 80% of the amplitude.
3. **Then the calorimeter matters:** from 65% (CLD) to 89% (best design), because the photon gives the B direction.

The statistical error on S and C scales as 1/amplitude. The reference gains a factor 2.1, worth 4.5 times more data.

## Numbers

| Design | σ_t, vertex only (fs) | of which photon momentum (fs) | amplitude kept | **σ_t, with direction (fs)** | **amplitude kept** |
|---|---|---|---|---|---|
| reference (Delphes) | 83 ± 4 | 5 | 0.37 ± 0.02 | 29 ± 2 | 0.80 ± 0.01 |
| reference, emulated | 80 ± 4 | 4 | 0.38 ± 0.02 | 29 ± 1 | 0.81 ± 0.01 |
| CLD | 87 ± 4 | 19 | 0.34 ± 0.02 | 46 ± 3 | 0.65 ± 0.02 |
| ALLEGRO | 84 ± 3 | 10 | 0.37 ± 0.02 | 30 ± 1 | 0.77 ± 0.01 |
| GRAiNITA | 85 ± 4 | 8 | 0.36 ± 0.02 | 27 ± 1 | 0.81 ± 0.01 |
| crystal | 85 ± 4 | 4 | 0.37 ± 0.02 | 22 ± 1 | 0.86 ± 0.01 |
| best | 83 ± 4 | 3 | 0.38 ± 0.02 | 18 ± 1 | 0.89 ± 0.01 |

- σ_t is the half width of the central 68%. "Amplitude kept" is the mean of cos(Δm_s·δt) over the simulated decays, so it includes the tails.
- 889 of 1,000 decays used: both kaons and the photon (above 2 GeV) reconstructed, and a valid vertex fit.
- B0→K*0γ for comparison (reference): 32 fs, and 20 fs with the direction. The B0 oscillates 35 times more slowly, so the loss is negligible.

## Why it works

The two kaons open by only 28 mrad. Their vertex is precise across the flight (14 μm) but poor along it (139 μm). The photon makes the B fly at an angle to the kaon pair (median 165 mrad), so the crossing point of the two lines fixes the flight length. The primary vertex adds only 3 μm.

## Assumptions and limits

- Reference tracker and vertex detector in every design. Only the photon changes.
- Candidates are matched to truth: this measures resolution, not efficiency, background or selection effects.
- The constraint uses each design's average photon resolution from the K*γ sample. Its error estimate is right to about 20% (pulls 0.85–1.22).
- Delphes tracking has no pattern-recognition errors for close tracks. Two kaons 28 mrad apart need a check in full simulation.
- Tails remain: the RMS is about 75–90 fs with the direction.

## Is a dedicated FCC-ee study worth it?

**Yes, if it is about decay time and calorimeter choice.** Repeating the CEPC projection would add little.
Closest work: CEPC [arXiv:2512.23992, v2 of 17 November 2026]. No FCC-ee study of this mode was found in a limited search.

| | CEPC paper | What we would add |
|---|---|---|
| Calorimeter | one, 17%/√E ⊕ 1%, no comparison | six designs on the same events |
| Decay time | vertex distance, 76 fs | flight-direction constraint, 18–46 fs |
| Largest error on S | time resolution, 0.008 of 0.010 systematic | the resolution itself improves |
| Backgrounds | Z→qq̄ with weights of about 3,000 | exclusive K*γ, φπ0, B0→φγ |

Scaling the CEPC statistical error on S (0.010) by the amplitude kept and to 6×10¹² Z, with their efficiency, purity and tagging:

| | vertex only | CLD | reference | best |
|---|---|---|---|---|
| σ(S), statistical | about 0.009 | 0.005 | 0.004 | 0.004 |

- CLD to best is a factor 1.4 in σ(S), or 1.9 in data. This is a scaling, not a fit.
- **A_ΔΓ gains little:** it needs no oscillation, and Γs, ΔΓs and the background shape limit it.
- **Theory may limit S first:** the SM value is quoted to ±0.002, but a cautious charm-loop error is about ±0.03.
- **First gate:** the direction constraint and the two close kaon tracks must hold in full simulation.

## Next steps

1. φγ candidate builder (K⁺K⁻ in a φ window), from the K*γ one, with the direction constraint as a second decay time next to the standard one.
2. Projection of S, C and A_ΔΓ with tagging power 23.6, 37.4 and 50%, per design.
3. Exclusive backgrounds: K*γ with a misidentified pion, φπ0, B0→φγ.
4. Same study for B0→K*0(K_Sπ0)γ, where the same constraint is needed because the K_S flies.

**For the PI to decide:** should the direction-constrained decay time become the reference method, with the vertex-only one kept for comparison with CEPC and LHCb?

## Reproduce

```bash
myenv/run python scripts/fccstudy.py config/studies/bs2phigamma_v6_pilot.yaml stage0 local
source external/FCCAnalyses/setup.sh
python3 studies/phigamma/decay_time_resolution.py --mode phigamma --input FILE --out OUT.json
```
Data: `docs/data/phigamma_decay_time_20261223.json`. Physics context: `docs/NEW_PHYSICS_REVIEW_2026-12-23.md`, section 3.
