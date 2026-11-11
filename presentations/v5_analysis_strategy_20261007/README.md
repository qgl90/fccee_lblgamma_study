# v5 analysis strategy and Stage 1 selection (7 October 2026)

Beamer deck: physics goal, staged analysis strategy, the v5 Stage 1
reconstruction and selection of Λb→Λ⁰γ, the 27-feature BDT, and the completed
Stage 2 processing at a loose BDT score threshold of 0.4. The Stage 2 score
cut is a storage preselection; the final analysis working point and vetoes
remain to be chosen.

Build from this directory with `bash build.sh`. Regenerate `counts_20261007.tex`
(Stage 1 counts and per-sample BDT weights) with `python3 make_tex_macros.py`.

## Sources of the statements

| Content | Source |
|---|---|
| Selection values | `config/lb_reco_v5_training.json` (SHA-256 `c35ba612be74c79e2f671fffaef3b3252650263107d7ac63ad9b7029500b08f1`) |
| Builder logic | `analysis/studies/lb_candidate_builder.h` (`edb19bee0dca010b973e7c7dff93e549d1998a1f7ea1970961ed5f7c8af8e3ec`), `lb_event_selection.h`, `lb2lambda_gamma_baseline.py`, `lb2lambda_gamma_reco_v5.py` |
| Truth definition | `analysis/studies/lb_candidate_truth.h` |
| Flavour tagging | `analysis/studies/flavour_tagging_v5.py`; pilots in `docs/STAGE1_V5_FLAVTAG_SIGNAL_PILOT_2026-10-05.md` and `docs/STAGE1_V5_ZFLAVOUR_PILOT_2026-10-06.md` |
| Photon container | `cards/card_IDEA.tcl`, `PhotonEfficiency` block |
| Samples and seeds | `config/lbgamma_v5_forced_modes_1m_campaign.yaml` |
| Normalisation | `config/stage1_v5_weighted_comparison.json` (`f2b0bec2c6ef94ccc87073a8068a836b89a81aa5d3723a21d6c583121dbae301`) |
| BDT features | `config/lb_bdt_features_v5_flavtag.json` (`e0c08e6f41331e10bb97fbb5f2795be01ba8e613107d22790d7dbc8c7b5da2d4`) |
| v3/v4 to v5 change | diff of `config/lb_reco_preselection_15mev_45_65_3d.json` against the v5 config (only the Λ⁰ window changes, ±15 → ±12.5 MeV) |

Repository HEAD at drafting: `b51defb`. The working tree has uncommitted changes; see `git status`.

## Stage 1 counts slide

`counts_20261007.json` (SHA-256 `2c32f78913035835836e403b6df53e52bdaaf2092b79471f5253a23ff83d638e`) sums the
`eventsProcessed` and `eventsSelected` parameters and the candidate vectors of
every ROOT file found on 7 October 2026 under:

- `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/{zbb,zcc,zss}_full_condor/stage1_v5_flavtag_20261006/`
- `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage1_v5_forced_modes_1m_20261006/`

Zbb has 1163 files; Zcc and Zss each have 1200 files. Candidate rows and truth
matches were counted only for the forced modes. The offline-region count uses `lb_energy >= 10.5` and
`|lb_lambda_mass - 1.115683| <= 0.0125`. To regenerate:

```bash
OUT=counts_YYYYMMDD.json env -u PYTHONPATH -u PYTHONHOME ../../myenv/bin/python -I \
  sum_stage1_v5_counters.py Lb2LambdaGammaPhysics Lb2LambdaGamma Lb2LambdaEtaPhysics Lb2LambdaPi0Physics
```

`counts_20261007.tex` holds the TeX macros generated from that JSON. Replace
both files together when the Zbb/Zcc campaigns are complete and frozen.

## BDT slides

Statements on the BDT slides come from the training code as it stood when the
deck was drafted:

| Content | Source (SHA-256) |
|---|---|
| Per-chunk feature extraction | `studies/reconstruction/extract_v5_chunk_rdf.py` (`13931c3ed01fd0f649dcbf86e985638a41abe92d5b0dad51c2aedcaab7130909`), `flatten_v5_snapshot_to_parquet.py`, `scripts/condor_v5_training_parquet.sub` |
| 27 features and their definitions | `FEATURES` in `studies/reconstruction/audit_v5_bdt_features.py` (`911b76d0504d57deb4bb2b9950c46f1d66906cda7224d5f8b197453a87732006`) |
| Sample weights | `studies/reconstruction/prepare_v5_bdt_training_from_parquet.py` (`7d631dbf45be017fa2b80f41e48f995615dc1e96d3acdb5fd1a8b5d4600642a4`) |
| Split, class normalisation, XGBoost settings, plots | `studies/reconstruction/train_v5_weighted_bdt.py` (`a68eba8c33b50596d565c4e9e080442a90b1503cfaee85bcd4cac7fbf4c2d9db`) |

The weight table uses the full Stage 1 inventory in `counts_20261007.json`.
The training uses only files with a Parquet shard, so its per-sample weights
follow the same rule `N_Z·B_k / Σ eventsProcessed` with its own denominator.
Take the final values from the prepared-dataset summary written by
`prepare_v5_bdt_training_from_parquet.py`.

The 27-feature training set (`v5_stage1_user_proposed_27_features`) is not
the same as the 26-column `v5_offline_plus_flavtag` in
`config/lb_bdt_features_v5_flavtag.json`.

### Filling the plot slides after training

When `train_v5_weighted_bdt.py` has finished, run:

```bash
python3 collect_bdt_figures.py TRAIN_OUTPUT_DIR   # the --output-dir given to training
bash build.sh
```

This copies the weighted ROC, test-score, correlation and importance outputs
into `figures/`. It also splits `feature_distributions_physical_weights.pdf`
into `figures/feat_<feature>.pdf`, one file per feature in the order of
`training_summary.json`. Source paths and SHA-256 values go to
`figures/SOURCES.md`. Any figure that is missing stays as a labelled
placeholder.

## Signal cutflow slides

An estimate from the full first chunk (10,000 events) of
`/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage0_v5_forced_modes_1m_20261006/chunks/Lb2LambdaGammaPhysics_nev1000000_chunk0_IDEA_edm4hep.root`,
run with the PI's approval for 10k events. The v5 cutflow is a new v5 variant
of the v3 truth-gated diagnostic: `analysis/studies/lb2lambda_gamma_cutflow_v5.py` +
`lb_signal_cutflow_v5.h`, which keep the v3 files unchanged. The audit is
`studies/reconstruction/audit_signal_losses_v5.py`, and the plot of losses
against decay distance is `studies/reconstruction/plot_v5_signal_losses_vs_radius.py`.
Run single-threaded (`--ncpus 1` with `--nevents`): the audit matches cutflow
rows to generated events by position.

```bash
source external/FCCAnalyses/setup.sh
fccanalysis run analysis/studies/lb2lambda_gamma_cutflow_v5.py \
  --files-list <chunk0 EDM4hep above> \
  --output Lb2LambdaGammaPhysics_chunk0_cutflow_v5_10000events.root --nevents 10000 --ncpus 1
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/reconstruction/audit_signal_losses_v5.py \
  --mc <chunk0 EDM4hep> --cutflow outputs/analysis/studies/Lb2LambdaGammaPhysics_chunk0_cutflow_v5_10000events.root \
  --output-dir outputs/plots/reconstruction/v5_signal_cutflow_physics_chunk0_10000
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/reconstruction/plot_v5_signal_losses_vs_radius.py \
  --mc <chunk0 EDM4hep> --cutflow <same cutflow ROOT> \
  --output-dir outputs/plots/reconstruction/v5_signal_cutflow_physics_chunk0_10000
```

| File | SHA-256 |
|---|---|
| cutflow ROOT `outputs/analysis/studies/Lb2LambdaGammaPhysics_chunk0_cutflow_v5_10000events.root` | `eb9eca897ec95c2932ea81a1a591d5c6573f4e9e691c4f633faef3e7c6238deb` |
| `figures/v5_signal_loss_audit.png` (= `signal_loss_audit.png`) | `c503f2cb12210b21b2d217933eaf93fe53164dcee9a86bac0296f8785042a5ba` |
| `v5_signal_loss_audit_10000.json` (= `signal_loss_audit.json`) | `b27351c2caf2f86b2c950e13eca05ca894582b289a81c2a7f5fb8bcfa5d086e8` |
| `figures/v5_signal_losses_vs_lambda_decay_distance.png` | `96807d396d8d561b51472403d5e497c87c7d8aff36a3384aacbbc333994f7372` |

Closure check: the 5437 events that pass the final cutflow stage are exactly
the events in which the production v5 Stage 1 tuple
(`stage1_v5_forced_modes_1m_20261006/Lb2LambdaGammaPhysics_nev1000000_chunk0_IDEA_edm4hep/chunk_0.root`)
has a truth-matched candidate with E(Λb) ≥ 10.5 GeV. An earlier 1,000-event
run, used for development, gave 519/1000 with the same closure.

## Feature distribution slides

The 27 `figures/feat_<feature>.png` files are copied from
`/tmp/rquaglia/v5_bdt_all_20261007/feature_comparisons/`. Those plots were
produced in the parallel training session from
`/tmp/rquaglia/v5_bdt_all_20261007/prepared/v5_stage1_bdt_all_27features.parquet`:
truth-matched signal against the physically weighted Zbb+Zcc+Zss mixture,
unit-normalised, 50 bins over the 0.5–99.5% quantiles. Their summary is
`figures/feature_comparison_summary.json` and their SHA-256 values are in
`figures/FEATURE_COMPARISON_SOURCES.sha256`. They show all candidates; no BDT
cut is applied.

## BDT result and Stage 2 slides

The completed training, run in the parallel session, is
`/tmp/rquaglia/v5_bdt_all_20261007/model_complete/`. Its inputs are the
prepared dataset
`/tmp/rquaglia/v5_bdt_all_20261007/prepared/v5_stage1_bdt_all_27features.parquet`
(SHA-256 `a71071da459fdca60b75722623e7ca751c7b1ac3efd1937fb9193d5094187854`),
built from 100 signal, 1155 Zbb, 1184 Zcc and 1196 Zss Parquet shards as
recorded in `selected_features.json`.

| Model file | SHA-256 |
|---|---|
| `v5_weighted_bdt_all27.json` (XGBoost) | `2d21679128d3fbef02269969a37d80936efdd5a8f96291e1a41f680299c2b442` |
| `v5_weighted_bdt_rbdt.root` (TMVA RBDT) | `d6631151e9af5be8b239cb3f555a2e0778dc989a12f9e376e48a92b11d3e16f9` |

`python3 collect_bdt_figures.py /tmp/rquaglia/v5_bdt_all_20261007/model_complete`
copied the correlation plots, `training_summary.json`, `feature_importance.csv`
and the per-feature `featdist_*.pdf` pages. Their hashes are in
`figures/SOURCES.md`.

The training's own ROC and score plots do not read on a slide (a linear ROC
axis at AUC 0.9998, clipped labels), so they are redrawn from the frozen model
without refitting:

```bash
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/reconstruction/plot_v5_bdt_performance.py \
  --model-dir /tmp/rquaglia/v5_bdt_all_20261007/model_complete \
  --output-dir outputs/plots/reconstruction/v5_bdt_model_complete_performance
```

The script rebuilds the event-level split with the training's seed and
fractions. It stops if the test candidate counts or the test AUC differ from
`training_summary.json`; both reproduce exactly.

| File | SHA-256 |
|---|---|
| `figures/roc_test_logx.png` | `bb1f19f522912cc0a798e6a94a728b6aefd3e332e8ba0692d1d71c249a5dbdfa` |
| `figures/score_test_expected.png` | `f638a25fe9511b793f13918a71d9a764160c5205ef485d3137db302b482ee96a` |
| `v5_bdt_working_points_test.json` | `626aaac355108e9c4ba5e504ff6207266cf801e54ed5e4fb2acec309fd56daee` |

The working-point table on the slide is generated from that JSON. All values
come from the test partition and are examples only; no threshold is adopted.
Expected yields scale the test weights by the test event fraction (0.35). They
cover all Stage 1 candidates, with no peak window and no π⁰/η veto.

The Stage 2 production completed on 7 October 2026. The output root is
`/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007/`.
All 3,963 chunks have a ROOT output and `.stage2.json` sidecar. The summary
script wrote `/tmp/rquaglia/stage2_v5_bdt0p4_20261007_summary/stage2_summary.md`.
It cross-checked Stage 1 `eventsSelected` against Stage 2 `events_in` for all
seven samples. The score threshold is BDT > 0.4; original Stage 1 branches are
kept, and passing candidates are marked with `v5_bdt_pass`.

## Stage 1/2 efficiency and PHSP acceptance figures

`make_stage_efficiency_plots.py` reads the per-file Stage 2 sidecars for the
full event-efficiency plot and reads the unselected PHSP Delphes EDM4hep files
for the generated angular denominator. Its PHSP numerator uses the
truth-matched candidate angle branch and checks candidate counts against each
sidecar; the sidecars confirm one truth-matched candidate per truth event for
this sample. The plots and JSON summaries are stored in `figures/`.

```bash
env -u PYTHONPATH -u PYTHONHOME myenv/run python \
  presentations/v5_analysis_strategy_20261007/make_stage_efficiency_plots.py --workers 1
bash presentations/v5_analysis_strategy_20261007/build.sh
```

The generated-angle denominator is every direct Λb/anti-Λb → Λ⁰(pπ)γ decay
found in the unselected PHSP Delphes files. The two efficiency curves are
unique truth-matched decays after Stage 1 and after Stage 2 (BDT > 0.4), in
bins of generated `cos(theta_p)`.

## BDT working-point slides

Source: the complete Stage 2 production
`/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v5_bdt0p4_20261007/`.
It has 100 signal, 1163 Zbb, 1200 Zcc, 1200 Zss, 100 Λη and 100 Λπ⁰ files,
with the model files and checksums in its `model/` folder. Command:

```bash
cd studies/reconstruction
../../myenv/run python -u scan_v5_stage2_fom.py --workers 32 \
  --output-dir ../../outputs/plots/stage2_v5_fom_scan_20261007
```

The loaded tables are cached under
`/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables/`. The cache is
reused only while the list of Stage 2 files is unchanged.
`fom_scan_20261007.json` is the scan output; the result and cutflow tables on
the slides are generated from it. Figure hashes are in
`figures/FOM_SCAN_SOURCES.sha256`.

What the scan does:
- **Method:** the score is chosen on validation events and quoted on test
  events. Each partition is scaled by its event fraction, computed with the
  training's split rule.
- **Window:** 5.4–5.9 GeV, from `config/v3_pseudoscalar_branching_scenarios.json`.
- **Floor:** a background species with fewer than 3 raw candidates is set to
  3 × its weight (95% CL upper limit for zero observed).
- **Armenteros boxes:** from v3 (`config/lb_armenteros_study.json` and the v3
  Armenteros review).
- **Λ⁰ window:** ±3 MeV, from the post-BDT resolution: 96.7% of signal and
  46.5% of non-matched Zbb kept (validation, score > 0.99).

The proposed working point is not adopted; the PI decides. The next step is
the π⁰/η veto on the chosen selection.

## Sensitivity, toy and veto slides (pages 44–60)

Generated by `python3 make_sensitivity_slides.py`, which writes
`sensitivity_section.tex` from the JSON outputs listed in its docstring;
rerun it after any change. Inputs, assumptions and commands are documented in
`rootfit_mh/studies/fccee_v5_shapes/README.md`. The figures are copied into
`figures/`:

| Prefix | Content |
|---|---|
| `toy_*` | toys, shapes and acceptance |
| `arm_*` | Armenteros plane |
| `veto_*` | π⁰/η veto variables |

They come from `rootfit_mh/studies/fccee_v5_shapes/out_score0p99684*/`,
`outputs/plots/stage2_v5_veto_diagnostics_20261007/` and
`/tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007/`.

The toys are 64 per scenario (32 jobs × 2, seeds 1901–1932) with the
`rootfit_mh` macro unchanged except for nData, nToys and the seed. One extra
toy (seed 1900) keeps its generated sample for the plots.
`toy_fit_example_lambda3_arm_narrow.json` checks that the PyROOT re-fit
reproduces the macro's fit of that sample.

On 7 October 2026 at 13:40 the deck did not build: the parallel session's new
slides reference `signal_gamma_efficiency_stage1_stage2.png` and
`phsp_costhetap_stage1_stage2_acceptance.png`, which did not exist yet. A
preview with placeholders for those two figures is in
`/tmp/rquaglia/fccee_lblgamma_study/v5_analysis_strategy_20261007_preview.pdf`.
