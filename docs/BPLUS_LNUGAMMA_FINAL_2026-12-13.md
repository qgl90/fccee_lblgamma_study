# B+ -> l+ nu gamma: deliverables and validation status (2026-12-13)

> **Correction, 2026-12-24:** the exclusive backgrounds were selected harder than the central sample. Corrected rate errors: 3.17% (e) and 2.28% (μ) with fixed templates (was 2.68% and 2.20%), 115% and 88% with finite simulation (`docs/data/bplus_lnugamma_combined_fit_20261224.json`). See `docs/CODE_REVIEW_FIXES_2026-12-24.md`.

## Scope

This is the reproducible deliverable index for the FCC-ee radiative-leptonic
feasibility study. It is a sensitivity study, not a branching-fraction or
differential measurement.

## Deliverables

| Work package | Deliverable | Location |
|---|---|---|
| WP1 | Theory review and finite-mass PHSP validation | `studies/bplus_lnugamma/theory.py`, `theory_massive.py`, `reweight_phsp.py`; `docs/BPLUS_LNUGAMMA_FINAL_2026-12-13.md` |
| WP2 | Inclusive Zbb composition and background inventory | `docs/BPLUS_LNUGAMMA_FIT_2026-12-13.md`; `docs/data/bplus_lnugamma_final_fit_4360_20261213.json` |
| WP3 | Dedicated signal and exclusive background production | `config/studies/bplus_lnugamma_exclusive_background_highstat.yaml`; `docs/BPLUS_LNUGAMMA_HIGHSTAT_COMBINED_2026-12-13.md` |
| WP4 | Reconstruction comparison and corrected-mass/thrust inputs | `docs/BPLUS_LNUGAMMA_FIT_2026-12-13.md`; `docs/data/bplus_lnugamma_control_regions_4360_20261213.json` |
| WP5 | Background rejection, neutral tag and control regions | same fit/control JSONs; 500 MeV veto validation |
| WP6 | Calorimeter response and reconstructed-signal closure | `docs/BPLUS_LNUGAMMA_RECO_DETECTOR_2026-12-13.md`; `docs/data/bplus_lnugamma_reco_detector_20261213.json` |
| WP7 | Simultaneous electron/muon rate fit | `docs/data/bplus_lnugamma_combined_fit_20261213.json`; `docs/BPLUS_LNUGAMMA_HIGHSTAT_COMBINED_2026-12-13.md` |
| WP8 | Detector-folded differential feasibility | `docs/BPLUS_LNUGAMMA_DIFFERENTIAL_2026-12-13.md`; `docs/data/bplus_lnugamma_differential_e_20261213.json`, `..._mu_...json` |
| WP9 | Global LCDA sensitivity A-D; E gated | `docs/BPLUS_LNUGAMMA_GLOBAL_LCDA_2026-12-13.md`; `docs/data/bplus_lnugamma_global_lcda_20261213.json` |
| WP10 | Binning stability, larger independent closure, toy fit and freeze | `docs/BPLUS_LNUGAMMA_BINNING_2026-12-13.md`; `docs/BPLUS_LNUGAMMA_LARGER_TOY_2026-12-13.md`; `docs/data/bplus_lnugamma_binning_unbinned_20261213.json`; `docs/data/bplus_lnugamma_binning_larger_20261213.json`; `docs/data/bplus_lnugamma_toy_fit_20261213.json` |
| WP10 | This index, web page and tests | `bplus_lnugamma.html#global-lcda`; `studies/bplus_lnugamma/test_*.py` |

## Key frozen numbers

- Charged tight-band signal/background: electron 60,158 signal, 10.239M
  background; muon 85,019 signal, 10.336M background.
- Fixed-MC charged precision: 2.68% (electron), 2.20% (muon); finite-Zbb-MC
  precision is 113% / 87% and is the limiting validation caveat.
- Reconstructed BDT signal acceptance: 25.1-25.2% across designs; tight
  acceptance 5.9-6.1%.
- Global fit, scenario D, best design: `sigma(lambda_Bu)/lambda_Bu = 4.59%`,
  `sigma(lambda_Bd)/lambda_Bd = 1.95%`,
  `sigma(lambda_Bs)/lambda_Bs = 1.40%`,
  `sigma(lambda_Bd/lambda_Bs) = 2.95%`.
- Scenario E is not evaluated: WP8 is signal-only and has no
  background-folded differential likelihood.

## Validation

- Charged-channel tests: 87 passed (theory, kinematics, veto, response,
  differential, binning and global-fit closures); the new toy/larger-sample
  scripts were `py_compile` checked and the page was rebuilt.
- `py_compile` clean for the changed modules.
- Site build: 16 pages, 82 assets.
- Browser checks of the detector-response, differential and global-fit
  sections.
- No observed FCC-ee data are used; all precision numbers are expected
  Asimov sensitivities.

## Residual gaps

- The larger independent sample improves the estimator closure but does not
  populate the native 14x9 grid; the full-sample fit is the reference.
- Background-folded differential `E_gamma*` and angular templates (E).
- Differential BDT acceptance/unfolding and detector systematics.
- Finite central-MC precision in the sub-percent signal region.
- D0/D*0 shapes and the remaining semileptonic/charmless backgrounds.
- Theory covariance, logarithmic moments and process-dependent power
  corrections in the global fit.
- The lattice/CKM/isospin/SU(3) inputs are named sensitivity assumptions and
  must be replaced by the collaboration's chosen external inputs before a
  physics claim.

## Web page

`https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/bplus_lnugamma.html#global-lcda`
