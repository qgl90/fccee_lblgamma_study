# Bs→φγ: statistical reach on S, C and A_ΔΓ per calorimeter design

2026-12-23. For the PI. 6×10¹² Z, **no background**, 1,000 simulated decays per design.

## Question

How precisely can the time-dependent Bs→φγ rate measure S, C and A_ΔΓ, and does the calorimeter matter?

## Answer

1. **σ(S) ≈ σ(C) ≈ 0.0023 for the reference**, with 23.6% tagging power. From CLD (0.0028) to the best design (0.0021) the error falls by a quarter, worth 1.8 times more data.
2. **The flight-direction method matters more than the calorimeter:** with the vertex-only time σ(S) is 0.0046, twice as large.
3. **A_ΔΓ does not depend on the calorimeter or the tagging.** It is limited by the Bs lifetime: 0.063 with today's Γs and ΔΓs, 0.023 with the errors CEPC expects, 0.011 if both were known exactly.
4. **These are best cases.** With CEPC's efficiency and their published errors as a guide, S could be up to 1.9 times worse: about 0.004 for the reference.

## S and C per design (Standard Model truth)

| Design | σ(S) at 23.6% | 37.4% | 50% | σ(C) at 23.6% | σ(S), vertex only, 23.6% |
|---|---|---|---|---|---|
| CLD | 0.0028 | 0.0022 | 0.0019 | 0.0028 | 0.0052 |
| ALLEGRO | 0.0024 | 0.0019 | 0.0016 | 0.0024 | 0.0047 |
| reference (Delphes) | 0.0023 | 0.0018 | 0.0016 | 0.0023 | 0.0046 |
| GRAiNITA | 0.0023 | 0.0018 | 0.0016 | 0.0023 | 0.0048 |
| crystal | 0.0022 | 0.0017 | 0.0015 | 0.0022 | 0.0046 |
| best | 0.0021 | 0.0016 | 0.0014 | 0.0021 | 0.0046 |

- The finite simulation adds 1–2% to the direction numbers and about 5% to the vertex-only ones.
- With the LHCb central values as truth (S = 0.43), σ(S) is 0.0026 instead of 0.0023 for the reference.

## A_ΔΓ (all designs alike)

| Γs and ΔΓs | σ(A_ΔΓ) |
|---|---|
| today: ±0.0024 and ±0.0035 ps⁻¹ | 0.063 |
| CEPC-era: ±0.00072 and ±0.0024 ps⁻¹ | 0.023 |
| known exactly | 0.011 |

A lifetime measurement in a control channel on the same data is therefore essential for A_ΔΓ.

## What it means for the physics

- **Comparison:** LHCb with 300 fb⁻¹ expects 0.025 on S; CEPC expects 0.010 statistical and 0.010 systematic.
- **S is about 2 Im(C7′/C7)**, so 0.0023 corresponds to about 0.1% on Im(C7′/C7). A_ΔΓ is about 2 Re(C7′/C7).
- **Theory limits S first.** The Standard Model value is quoted to ±0.002, but a cautious charm-loop error is about ±0.03, ten times our error.

## Method

- 3.0×10⁶ produced decays (f_s = 0.10, B(Bs→φγ) = 3.4×10⁻⁵, B(φ→K⁺K⁻) = 0.489). 78–83% are selected in the B peak, so 2.4×10⁶ events.
- The simulated difference between measured and true decay time of each design is folded into the decay rate, in four bins of true time. Tails are included.
- The error comes from a fit of S, C, A_ΔΓ, Γs and ΔΓs to the shape, with Γs and ΔΓs constrained to their measured values.

**Checks**

| Check | σ(S) | σ(C) | σ(A_ΔΓ) |
|---|---|---|---|
| CEPC inputs (943,000 events, 76 fs), ours without background | 0.0070 | 0.0076 | 0.020 |
| CEPC published, with 7% background | 0.010 | 0.009 | 0.021 |
| Our toys, 241,000 events: mean fit error / spread of the fits | 0.0073 / 0.0072 | 0.0074 / 0.0077 | 0.035 / 0.037 |

The toys show no significant bias (200 toys, pull widths 0.99–1.07). The gap to CEPC on S is not fully understood; background and their time acceptance are candidates.

## Limits

- **No background, and no BDT efficiency.** CEPC keeps 45% of the decays; we count about 80%. That alone raises every S and C error by 1.34.
- No systematic errors. Resolution, tagging and background shape will matter at 0.002: CEPC quotes 0.008 on S from the time resolution alone, with S = 0.43 as truth.
- Efficiency is taken as flat in decay time, as seen within 3% per time bin without a flight cut. A_ΔΓ is sensitive to a slope.
- One average resolution per time bin. A fit using the error of each decay would do slightly better.
- Tagging power is an assumption, the same for all designs. Reference tracker and vertex detector everywhere; the direction method still needs full simulation.

## For the PI to decide

Next step. Proposal: a larger Z→bb̄ sample to train a φγ BDT, so that the background enters this projection. I would measure the time per event first and bring you the cost before running anything.

## Reproduce

`myenv/bin/python studies/phigamma/cp_projection.py --out OUT.json` (about 5 minutes). Numbers: `docs/data/bs2phigamma_cp_projection_20261223.json`.
