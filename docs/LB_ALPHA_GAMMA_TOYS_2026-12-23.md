# Λb→Λγ: precision on α_γ with f(Λb) = 0.084

2026-12-23. For the PI. Replaces the scaled estimate of 0.0047. The published result at f(Λb) = 0.10 does not change.

## Question

How well can α_γ be measured at 6×10¹² Z when the Λb fraction is 0.084 instead of 0.10?

## Answer

**σ(α_γ) = 0.0049**, statistical, with the Λη background left free in the fit. It is 0.0047 if there were no Λη background.

| f(Λb) | Signal events | σ(α_γ), no Λη background | σ(α_γ), Λη free in the fit |
|---|---|---|---|
| 0.10 | 334,000 | 0.0042 | 0.0044 |
| **0.084** | **281,000** | **0.0047** | **0.0049** |

- **The method is unchanged:** the 0.10 row reproduces the published 0.0042 and 0.0044 with new random seeds.
- **Λη cannot be ignored:** leaving it out of the fit shifts α_γ by −0.049 ± 0.0004, ten times the statistical error.
- **The fits behave:** all 640 converged. When the fit contains every component, the bias is below 0.001 and the pull widths are 0.95–1.05 (± 0.06).

## What changed

- f(Λb) scales the Λγ signal and the Λη feed-down by 0.84. The 661,000 Z→qq̄ background events, all shapes and the acceptance are the same.
- 128 toys per configuration, generated at α_γ = 0.82, full fit range 4.7–6.5 GeV.
- Cross-check with the original macro at 0.084, no Λη, 64 toys: σ(α_γ) = 0.0047, pull width 0.97 ± 0.09, same as the main toys.

## Does the calorimeter change the reach?

**Yes, moderately: from 0.0051 (CLD) to 0.0040 (best design).** That is 1.6 times more data. A narrower peak has less background under it and separates better from Λη.

| Design (table v4) | Mass width (MeV) | σ(α_γ), no Λη | σ(α_γ), Λη free |
|---|---|---|---|
| CLD | 97 | 0.0048 | 0.0051 |
| reference (Delphes) | 82 | 0.0047 | 0.0049 |
| ALLEGRO | 58 | 0.0044 | 0.0046 |
| GRAiNITA | 45 | 0.0043 | 0.0044 |
| crystal | 30 | 0.0041 | 0.0042 |
| best | 20 | 0.0040 | 0.0040 |

- **The gain is limited** because the fit already uses the full mass shape. With no background at all, σ(α_γ) would be 0.0037.
- f(Λb) = 0.084. Direct calculation with the toy-fit model, no new toys. It matches 11 toy results to 0.00002.
- Only the mass shapes change. Yields, BDT, acceptance and Z→qq̄ background are those of the reference detector, so a selection tuned per design could gain more. Widths come from 1,000 events (about 5%).
- This replaces the per-design toys of 5 December, made with table v1. There the crystal width was wrong (101 MeV).

## Limits

- Statistical error only. The Λ decay parameter adds about 0.004.
- The same model generates and fits the toys, so a wrong model would not show.
- Few simulated background events: 224 fix the mass shape in the full range.
- The fit uses α_Λ = 0.754 and the generator 0.642. This does not affect σ here, but matters for any absolute α_γ.
- 0.084 ± 0.011 is the fraction of all b baryons, so it is an upper value for Λb alone.
- The toys are for the reference detector. The background has no per-design shape or yield yet.

## Reproduce

```bash
R=rootfit_mh/studies/fccee_v5_shapes; REF=$R/out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow
myenv/run python $R/rescale_flb.py --reference $REF --output-dir IN
myenv/run python $R/toys_with_feeddown.py --inputs IN/fit_inputs.json --feeddown IN/feeddown/feeddown_lambda_eta.json \
  --output-dir OUT --configs ref,eta_free,eta_ignored --toys 128 --per-job 4 --seed 31000      # 0.10: REF inputs, seed 21000
```
Mass resolution: `rootfit_mh/studies/fccee_v5_shapes/alpha_vs_mass_resolution.py --out docs/data/lb_alpha_vs_mass_resolution_20261223.json`.
Numbers: `docs/data/lb_alpha_gamma_toys_flb0084_20261223.json`. All toys: EOS `lblgamma/outputs/toys_flb0084_20261223/`.
