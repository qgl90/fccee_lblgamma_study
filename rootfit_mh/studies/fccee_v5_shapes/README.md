# FCC-ee v5: from the selected dataset to the α_γ sensitivity toys

This folder turns the v5 Stage 2 selection into inputs for the `rootfit_mh`
mass–cos θp fit (`Lb2LGamma (1).C` with `dGoverdctPSigPdf`). It runs that
macro unchanged as toys to estimate the statistical precision on α_γ. Every
step reads the Stage 2 tables built by
`studies/reconstruction/v5_stage2_tables.py`. Those are the complete
`/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007/`
outputs, cached in `/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables/`.

## Selection

The selection scenarios come from `studies/reconstruction/scan_v5_stage2_fom.py`.
The PI choice is BDT score > 0.99684, fitted |m(pπ) − m_Λ| ≤ 3 MeV, and the
narrow Armenteros K⁰S veto (`lambda3_arm_narrow`). The same chain is run for
the alternatives: `baseline`, `lambda3`, `lambda3_arm_broad`, and
`lambda3_arm_narrow_pi0` / `_pi0eta`. The last two add the photon-pair veto,
rejecting |m(γγ) − m_π⁰| ≤ 20 MeV and |m(γγ) − m_η| ≤ 50 MeV. Partners are
same-hemisphere type-22 photons, and a candidate without a partner passes.

## Steps and commands

Run from the repository root.

```bash
# 1. Acceptance in cos θp, stage by stage (PHSP, true angle) + generator flatness check
myenv/run python rootfit_mh/studies/fccee_v5_shapes/acceptance_by_stage.py \
  --output-dir rootfit_mh/studies/fccee_v5_shapes/out_score0p99684/acceptance_by_stage --check-generated

# 2. Shapes and yields -> macro inputs, per scenario
cd rootfit_mh/studies/fccee_v5_shapes
../../../myenv/run python derive_fit_inputs.py --signal-model gaussian --bkg-angle-score-cut 0.9 \
  --output-dir out_score0p99684_gaussian_bkgangle0p9
../../../myenv/run python derive_fit_inputs.py --signal-model dscb --bkg-angle-score-cut 0.9 \
  --output-dir out_score0p99684_dscb_bkgangle0p9
../../../myenv/run python derive_fit_inputs.py --signal-model dscb --bkg-angle-score-cut 0.9 --alpha-gen 0.82 \
  --output-dir out_score0p99684_dscb_bkgangle0p9_alpha0p82
# config B (lambda3_arm_narrow_floatshapes): same inputs, Lb2LG.input without the C flag on aP1..aP4, massBCB, sigmaCB
# alpha_gamma scan: lambda3_arm_narrow_alphagen{0p0,0p5,1p0} (same inputs, generated alphaG changed)
../../../myenv/run python background_shape_vs_score.py --output-dir out_score0p99684_gaussian_bkgangle0p9/background_checks
cd ..

# 3. Toys: 32 jobs x 2 toys + one single-toy plotting job, per scenario
./run_fccee_toys.sh fccee_v5_shapes/out_score0p99684_gaussian_bkgangle0p9/lambda3_arm_narrow \
  /tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007/gaussian_lambda3_arm_narrow 32 2 32

# 4. Results and plots
env -u PYTHONPATH -u PYTHONHOME ../../myenv/bin/python analyze_toys.py <toy_dir> --label "<scenario>"
../../myenv/run python toy_fit_example.py --toy-dir <toy_dir> --output <toy_dir>/toy_fit_example.png
../../myenv/run python fccee_v5_shapes/compare_toy_to_expectation.py --toy-dir <toy_dir> \
  --inputs fccee_v5_shapes/out_score0p99684_gaussian_bkgangle0p9/<scenario>/fit_inputs.json \
  --output <toy_dir>/toy_vs_expectation.png
```

## Statistics scan and Λη feed-down

```bash
# sigma(alpha_gamma) vs dataset size: nData = k (S+B), fixed purity (macro toys)
cd rootfit_mh/studies
./run_yield_scan.sh fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow \
  /tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007 "0.25 0.5 1.5 2"
# (analyze_toys.py on each _nscale<k> directory, then)
../../myenv/run python fccee_v5_shapes/plot_yield_scan.py \
  --reference /tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007/dscb_lambda3_arm_narrow \
  --scan-base /tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007 \
  --output ../../presentations/v5_sensitivity_talk_20261007/figures/sigma_vs_dataset_size.png

# Lambda_b -> Lambda eta feed-down: lineshape from the forced sample after the same selection
cd fccee_v5_shapes
I=out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow
../../../myenv/run python derive_feeddown_template.py --output-dir $I/feeddown
# toys with the feed-down as a third component (standalone PyROOT, macro PDFs)
../../../myenv/run python toys_with_feeddown.py --inputs $I/fit_inputs.json \
  --feeddown $I/feeddown/feeddown_lambda_eta.json \
  --output-dir /tmp/rquaglia/fccee_lblgamma_study/toys_v5_feeddown_20261007/lambda3_arm_narrow \
  --toys 128 --per-job 4 --workers 8
```

- **Statistics scan.** Scaling nData at fixed f_sig is equivalent to scaling
  N_Z. The 1 × point is the reference DSCB, α_γ = 0.82 run.
- **Λη lineshape.** Mass and cos θp are uncorrelated (correlation −0.0003), so
  the model is factorised:
  - mass: a DSCB core at the kinematic edge with a long low-mass tail, plus a
    small flat term (χ²/ndf 1.35, MINUIT status 3: the covariance is
    approximate, the shape is fine). A polynomial × erfc edge model fitted
    worse (χ²/ndf ≈ 3);
  - cos θp: a 4th-order RooPolynomial (χ²/ndf 2.07).
  The shape is taken at the final score; at score > 0.9 the low-mass side is
  flatter. The 2D MC histogram is also written, for the `eta_template`
  configuration (generate from the histogram, fit with the parametric shape).
- **Feed-down toys.** Configurations: `ref` (no Λη; validates the driver
  against the macro toys), `eta_ignored`, `eta_free`, `eta_fixed`,
  `eta_template`. The expected Λη yield is 9.1 × 10⁴ for B = 9.3 × 10⁻⁶
  (LHCb 2015). Λπ⁰ (441 expected) is not included.

## What enters the toy model

| Component | Source |
|---|---|
| Signal mass | Gaussian fitted to selected HELAMP truth-matched signal (validation + test). It is written as the macro's DSCB with α_L = α_R = 10 and n = 100, identical within ±10σ. The DSCB fit (`--signal-model dscb`) is a variant. |
| Signal cos θp | The macro's (1 − α_γ · 0.754 · cos θp) × ε(cos θp). ε is the Legendre-4 c1P…c4P fitted with `dGoverdctPSigPdf` at α_γ = 0 to the selected PHSP truth-matched reconstructed cos θp. PHSP was never seen by the BDT, so all its events are used. |
| Combinatorial mass | Exponential fitted to the weighted non-matched Zbb+Zcc+Zss at the **final** score (validation + test). |
| Combinatorial cos θp | 4th-order polynomial fitted to the same background at **score > 0.9**, same Λ⁰, Armenteros and veto cuts, over the **full** 4.7–6.5 GeV range. |
| f_sig, nData | Expected S and B in 4.7–6.5 GeV for N_Z = 6×10¹² at the final selection. B per species is max(N_raw, 3) × weight. |
| Generated α_γ | Reference: 0.82, the LHCb value (arXiv:2111.10194), with a scan at 0, 0.5 and 1. The first iteration used +1; the sign comes from the HELAMP closure. |

The reference toys use the DSCB signal (μ = 5619 MeV, core σ = 81.6 MeV,
α_L = 1.44, α_R = 1.45, n at its limit of 100), because the Gaussian fits the
selected signal poorly (χ²/ndf ≈ 60). The Gaussian, α_γ = 1 set is kept as a
cross-check in `toys_v5_20261007/`.

## Assumptions

- The same PDF generates and fits the toys, so no mis-modelling is tested. All
  shapes are fixed at their derived values; their MC-statistical
  uncertainties are not propagated.
- Free parameters per toy: configuration A uses α_γ, f_sig and the
  combinatorial slope, as in the macro. Configuration B also frees the
  combinatorial cos θp coefficients aP1–aP4 and the signal mass and width. Fit start values are 0.1, 0.8 f_sig and 0.5 × slope.
- nData is fixed to the expected S + B, with no Poisson fluctuation.
- Λb and anti-Λb are combined. The HELAMP closure gives compatible α_γ for the
  two charges.
- The cos θp resolution is neglected: the reconstructed and true PHSP
  acceptances agree.
- Not modelled: the Λη/Λπ⁰ feed-down (about 9% of nData for the chosen
  selection) and systematic uncertainties.

## Checks behind the choices

- **Generator flatness.** PHSP Stage 0 chunk 0 (10,000 decays) gives χ²/ndf =
  0.91 against a flat cos θp distribution.
- **Closure.** The HELAMP signal fitted with the PHSP acceptance fixed gives
  α_γ = +0.850 ± 0.004. The expected value is 0.642 / 0.754 = 0.852 (generator
  α_Λ over the PDF's α_Λ). This validates the acceptance, the PDF and the sign.
- **Generator-level closure** (`generator_level_closure.py`). All 10⁶
  generated HELAMP decays, before reconstruction, are fitted with the same PDF
  and a flat acceptance, giving α_γ = 0.8502 ± 0.0020. PHSP gives
  −0.0025 ± 0.0023. The reconstruction-level fits with the PHSP acceptance
  reproduce the generator value in all six selection scenarios, with
  |Δ| ≤ 0.0016 (≤ 0.4σ, conservative because the samples overlap).
- **Acceptance by stage.** Stage 1, the BDT and the Λ⁰ window keep the
  acceptance flat (max/min across bins about 1.13). The narrow Armenteros veto
  sculpts it (max/min 1.51) and costs 14% of the signal. Armenteros α is tied
  to the decay angle; see `armenteros_alpha_vs_costhetap.png`.
- **Background mass slope depends on the BDT score.** It goes from
  −0.00 ± 0.02 /GeV (score > 0.5) to −1.48 ± 0.15 /GeV at the final cut, so it
  is taken at the final cut only (`background_shape_vs_score.json`).
- **Background cos θp is compatible across scores and mass regions.** The low
  sideband, the signal window and the high sideband agree within errors at
  score > 0.9, so the factorised, softened-BDT shape is used. At the final
  score, 224 MC events in 10 bins gave an artefact: bumps and a drop to zero at
  |cos θp| → 1.
- **Composition of the remaining background.** At the final cut, 111 of 224
  non-matched candidates have a photon from a Λb; for 94 of them the Λ comes
  from a Σ⁰. This is Λb→Σ⁰(→Λγ)γ with the soft photon lost: partially
  reconstructed, with a median mass of 5.04 GeV. The single exponential absorbs
  it.

## Outputs

- `out_score0p99684*/`: per-scenario `fit_inputs.json`, `Lb2LG_ForGeneration.input`,
  `Lb2LG.input` and diagnostic plots, plus `fit_inputs_summary.json`.
- `/tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007/<model>_<scenario>/` (Gaussian, α_γ = 1) and
  `/tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007/dscb_<scenario>/` (DSCB, α_γ = 0.82, configs A/B and scan):
  `toys_merged.root`, `toy_summary.json`, `toy_pulls.png`,
  `toy_fit_example.png/json` and `toy_vs_expectation.png`.
- The slides are made by
  `presentations/v5_analysis_strategy_20261007/make_sensitivity_slides.py`,
  which writes `sensitivity_section.tex` from these JSON files.
