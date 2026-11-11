# Λb→Λγ at FCC-ee: v5 selection and α_γ sensitivity talk (PRELIMINARY)

This is a talk of about 30 slides plus backup (47 pages), built for presentation. The
detailed record is the working deck
`../v5_analysis_strategy_20261007/` (62 pages).

```bash
bash build.sh   # runs make_talk.py, then pdflatex twice -> v5_sensitivity_talk_20261007.pdf
```

`make_talk.py` fills the markers in `talk_template.tex` from the frozen JSON
outputs listed below; edit the template, not `talk.tex`.

Figures are read from `figures/` and from
`../v5_analysis_strategy_20261007/figures/`. A missing figure is drawn as a
labelled placeholder, so the talk always builds, and the image appears on the
next build once it exists.

## Figures

Every figure on the talk is redrawn by the `plots/` scripts in one style,
`plots/talk_style.py` (mplhep LHCb2 base, fixed colours per sample, a
detector label, no "Preliminary"). Each script writes into `figures/` under
the name the template uses, and each runs in under a minute from frozen or
cached inputs:

```bash
for g in bdt selection toys stage1 feeddown; do ../../myenv/run python plots/fig_$g.py; done
```

`sigma_vs_dataset_size.png` comes from
`rootfit_mh/studies/fccee_v5_shapes/plot_yield_scan.py`, with the same style.

## Sync to GitHub / Overleaf

```bash
bash sync_presentation.sh "message"        # REDRAW=1 also regenerates every figure first
```

This builds the talk, exports it into the `presentation/` submodule
(github.com/qgl90/Fccee_presentation; the root `main.tex` is the Overleaf
main file), checks that it compiles there, then commits and pushes if
anything changed. The earlier deck stays in that repository under
`archive/2026-09-29_v3_review/`. After a push, update the pointer in the
analysis repository with `git add presentation`.

## Standalone export for Overleaf

```bash
python3 export_overleaf.py /afs/cern.ch/work/r/rquaglia/fcc_ee/fccee_lblgamma_talk
```

This writes a self-contained `main.tex` and `figures/` (only the figures that
are used), plus `PROVENANCE.md`, which records the analysis commit and the
source and hash of each figure. The export is a separate git repository
meant to be pushed to GitHub and synced to Overleaf. `main.tex` is
generated, so edits made on Overleaf must be ported back to
`talk_template.tex`.

## Number sources

| Content | File |
|---|---|
| Geometric acceptance | `outputs/plots/reconstruction/v5_geometric_acceptance/physics_chunk0_10000.json` (`studies/reconstruction/geometric_acceptance_v5.py`) |
| Stage 1 signal cutflow | `../v5_analysis_strategy_20261007/v5_signal_loss_audit_10000.json` |
| Stage 1/Stage 2 efficiencies | `../v5_analysis_strategy_20261007/figures/stage1_stage2_efficiency_summary.json` (parallel session) |
| BDT | `figures/training_summary.json`, `figures/feature_importance.csv` (working deck); `/tmp/rquaglia/v5_bdt_all_20261007/feature_comparisons/feature_binned_auc.csv` |
| Working point and cutflow | `../v5_analysis_strategy_20261007/fom_scan_20261007.json` |
| PHSP acceptance by stage | `rootfit_mh/studies/fccee_v5_shapes/out_score0p99684/acceptance_by_stage/acceptance_by_stage.json` |
| Toy inputs and checks | `rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_gaussian_bkgangle0p9/` (`fit_inputs_summary.json`, `background_checks/`) |
| Toy results (headline, DSCB, α_γ = 0.82 and scan) | `/tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007/dscb_lambda3_arm_narrow*/toy_summary.json` |
| Toy results (cross-check, Gaussian, α_γ = 1) | `/tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007/<model>_<scenario>/toy_summary.json` |
| Photon energy and resolution | `outputs/plots/stage2_v5_signal_photon_response_20261007/signal_photon_energy_resolution.json` (`studies/reconstruction/plot_v5_signal_photon_response.py`) |
| Toy fit example | `/tmp/rquaglia/fccee_lblgamma_study/talk_plot_cache/toy_fit_example.json` (`plots/fig_toys.py`, macro fit of the α_γ = 0.82 toy) |
| Statistics scan | `figures/sigma_vs_dataset_size.json` (`plot_yield_scan.py`) |
| Λη feed-down shape and toys | `rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow/feeddown/feeddown_lambda_eta.json`, `/tmp/rquaglia/fccee_lblgamma_study/toys_v5_feeddown_20261007/lambda3_arm_narrow/feeddown_toy_summary.json` |
| Residual background | `outputs/plots/stage2_v5_veto_diagnostics_20261007/residual_background_*.json` (`studies/reconstruction/residual_background_v5.py`) |

The full description of the toy procedure is in
`rootfit_mh/studies/fccee_v5_shapes/README.md`.
