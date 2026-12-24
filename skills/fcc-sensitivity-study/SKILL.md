---
name: fcc-sensitivity-study
description: Use when turning final selected yields and shapes into a photon-polarisation (alpha_gamma) sensitivity with the mass x cos(theta_p) toy fit, re-running or extending the v5 sensitivity toys, or assessing how a selection/detector change moves sigma(alpha_gamma).
---

# alpha_gamma sensitivity (offline, after Stage 2)

Code: `rootfit_mh/` (supplied RooFit macro `Lb2LGamma.C` + angular PDF
`dGoverdctPSigPdf.{h,cxx}`, from Marie-Hélène; keep unmodified) and drivers in
`rootfit_mh/studies/` — full recipe and assumptions in
`rootfit_mh/studies/fccee_v5_shapes/README.md`. Inputs come from the Stage 2
tables (`studies/reconstruction/v5_stage2_tables.py`) and the normalisation
configs; yields for any study come from `scripts/fccstudy.py ... yields`.

## Chain

1. `acceptance_by_stage.py` — PHSP-derived cos θp acceptance per stage.
2. `derive_fit_inputs.py --signal-model dscb --bkg-angle-score-cut 0.9 --alpha-gen 0.82 --output-dir out_<tag>`
   — signal DSCB mass, Legendre-4 acceptance (fit at α_γ=0 to truth-matched
   PHSP), combinatorial exponential (final cut) × poly4 in cos θp (looser
   score > 0.9), yields → `Lb2LG*.input`, `fit_inputs.json`, `fit_inputs_summary.json`.
3. `../run_fccee_toys.sh <inputdir> <outdir> NJOBS NTOYS SEED0` then `analyze_toys.py`.
4. Feed-down: `derive_feeddown_template.py`, `toys_with_feeddown.py`.
5. Dataset-size scan: `run_yield_scan.sh`, `plot_yield_scan.py`.

Reference (2026-10-07, `lambda3_arm_narrow`, DSCB, α_γ^gen = 0.82, 64 toys):
σ(α_γ) = 0.0042, pull width 1.06 ± 0.09; f_η free 0.0044.
Update 2026-12-24: that is for f(Λb) = 0.10; with f(Λb) = 0.084 (PI decision, 2026-12-23) it is 0.0047, or 0.0049 with f_η free: `docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md`.

## Rules

- Write toy outputs to a durable location (EOS or AFS `outputs/`), never only
  node-local `/tmp` (the 2026-10-07 toy outputs were lost that way). For many
  toys use lxhtc (skill `lxplus-htcondor`) with one seed per job.
- Quote the configuration: signal model, which parameters float/fixed, α_γ^gen,
  number of toys, nData and f_sig with their source yields file.
- Known limitations to state: same PDF generates and fits (no mis-modelling
  test); combinatorial is one exponential × poly4 for Zbb+Zcc+Zss (Λb→Σ⁰γ
  absorbed); Λπ⁰ not modelled; cos θp resolution neglected; Λb/Λ̄b merged;
  α_Λ = 0.754 hard-coded in the PDF vs 0.642 in the EvtGen files — check
  before quoting absolute biases; no systematics.
- A changed selection or detector scenario requires new yields AND new shapes
  (acceptance, mass resolution, background shape), not a rescaled σ.
