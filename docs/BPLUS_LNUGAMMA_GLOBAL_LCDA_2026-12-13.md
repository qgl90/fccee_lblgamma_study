# B+ -> l+ nu gamma: global LCDA sensitivity (2026-12-13)

> **Correction, 2026-12-24:** the charged-channel input errors are now 3.17% and 2.28% instead of 2.68% and 2.20%. The results here change by at most 0.01 percentage points. See `docs/CODE_REVIEW_FIXES_2026-12-24.md`.

## Question

What do the projected FCC-ee charged and neutral radiative measurements add to
the inverse-moment parameters, and which parameters remain prior-limited?

## Model and inputs

This is a Gaussian/Asimov sensitivity model, not a fit to FCC-ee data.  The
leading-power mapping is

\[
B(B\to X)\propto f_B^2/\lambda_B^2
\]

with fixed CKM, short-distance and process-dependent inputs.  Parameters:
`ln(lambda_Bu/lambda0)`, `ln(lambda_Bd/lambda0)`,
`ln(lambda_Bs/lambda0)`, `ln(f_B/f_B0)`, `ln(f_Bs/f_Bs0)`, `ln(Vub/Vub0)`.
`lambda0 = 0.35 GeV`, `f_B0 = 190.0 MeV`, `f_Bs0 = 230.3 MeV`,
`Vub0 = 0.0037`.

External inputs and named assumptions:

- `f_B = 190.0 +- 1.3 MeV`, `f_Bs = 230.3 +- 1.3 MeV`: rounded
  lattice-scale reference values, not a new FLAG average.
- `|Vub| = (3.70 +- 0.19) x 10^-3`.
- 10% isospin prior on `lambda_Bu/lambda_Bd`.
- 20% SU(3) prior on `lambda_Bs/lambda_Bd`.
- 5% theory floor on `ln R = ln[B(Bs)/B(B0)]`.
- Current `B0 -> gamma gamma` measurement `3.7 +- 2.4 x 10^-8`.
- Current `Bs` limit and current charged data are not inserted as central
  constraints.

FCC-ee inputs:

- Neutral: `gg_flavour_ratio_20261212.json`, all-flavour per-design
  projections, with the `sigma(B0)`, `sigma(Bs)` and `sigma(ln R)` covariance.
- Charged: `bplus_lnugamma_combined_fit_20261213.json`, fixed-MC tight-band
  precision 2.68% (electron) and 2.20% (muon).

## Scenarios

| Scenario | Content | sigma(lambda_Bu)/lambda_Bu | sigma(lambda_Bd)/lambda_Bd | sigma(lambda_Bs)/lambda_Bs | sigma(lambda_Bd/lambda_Bs) |
|---|---|---:|---:|---:|---:|
| A | external only | 23.85% | 21.65% | 29.48% | 20.00% |
| B | A + FCC-ee diphoton (best) | 10.19% | 1.97% | 1.40% | 2.98% |
| C | A + FCC-ee charged | 5.01% | 9.98% | 22.35% | 20.00% |
| D | A + both (best) | 4.59% | 1.95% | 1.40% | 2.95% |
| E | D + differential | not evaluated | - | - | - |

Scenario E is gated on the background-folded `E_gamma*` and angular
templates.  WP8 is signal-only and does not provide a differential
likelihood; no differential constraint is claimed.

## Result

- The diphoton measurement determines `lambda_Bd`/`lambda_Bs` at the
  percent level for the best design.
- The charged measurement determines `lambda_Bu` at 5.0% in scenario C;
  adding both gives 4.6% because the Vub/lattice prior still contributes.
- The combined fit gives a 2.95% precision on `lambda_Bd/lambda_Bs` at the
  best design.  The future-lattice scenario gives 2.8%; the present result is
  not dominated by the lattice prior alone.
- Scenario A/C ratio numbers are prior-limited by the named SU(3) assumption;
  they are not evidence for the ratio.
- The neutral diphoton projection, not the charged rate, drives the
  `lambda_Bs/lambda_Bd` improvement.

## Limits

- Leading-power mapping; logarithmic moments, process-dependent power
  corrections and short-distance matching are not fitted.
- The isospin and SU(3) priors are assumptions; scan them.
- The charged precision is the nominal-Delphes fixed-MC result, reused for
  every detector design.
- No detector covariance, background-shape uncertainty, tag calibration or
  theory covariance is propagated.
- E is not evaluated.
- These are expected sensitivities, not measurements.

## Reproduction

```bash
myenv/bin/python studies/bplus_lnugamma/global_lcda_fit.py \
  --out docs/data/bplus_lnugamma_global_lcda_20261213.json \
  --figure docs/data/bplus_lnugamma_global_lcda_20261213.png
```

Tests: `studies/bplus_lnugamma/test_global_lcda_fit.py`.
Web page: `https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/bplus_lnugamma.html#global-lcda`.
