# Study and artifact index

## Current nominal result: v5 (2026-10-06/07)

The active chain is **v5**; see [V5_NOMINAL_CHAIN.md](V5_NOMINAL_CHAIN.md) for
inputs, outputs, yields, the σ(α_γ) = 0.0042 toy result and open issues, and
[DECAY_STUDY_WORKFLOW.md](DECAY_STUDY_WORKFLOW.md) /
`skills/fcc-decay-study` for rerunning or adding a mode with
`scripts/fccstudy.py`. Regression: `config/studies/lbgamma_v5_production.yaml`
(`yields` reproduces the published numbers); smoke test:
`config/studies/lbgamma_v5_smoke.yaml` (all stages, 1k events per sample,
verified 2026-11-11).

**Update 2026-12-24:** 0.0042 uses f(Λb) = 0.10; with f(Λb) = 0.084 (PI decision, 2026-12-23) it is 0.0047, or 0.0049 with f_η free: `docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md`.

| Stage | v5 output (EOS `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/`) |
|---|---|
| 0 | `stage0_v5_forced_modes_1m_20261006/chunks/` (4 modes × 1M) |
| 1 forced | `stage1_v5_forced_modes_1m_20261006/` (400/400) |
| 1 inclusive | `{zbb,zcc,zss}_full_condor/stage1_v5_flavtag_20261006/` (Zbb 1163/1200, Zcc/Zss 1200/1200) |
| 2 | `stage2_v5_bdt0p4_20261007/` (7 samples + frozen `model/`) |
| yields | `presentations/v5_analysis_strategy_20261007/fom_scan_20261007.json` |
| fit | `rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/` |

Per-design Λb → Λγ signal, Λπ⁰/Λη feed-down and nominal Z→qq background:
`docs/LB_CALO_DESIGN_BACKGROUND_20261214.md`,
`docs/data/lb_calo_v3_design_yields_20261214.json`; the design-dependent Z→qq
term and the design-aware veto remain open.

## Whole-event calorimeter emulation and common chain (2026-12-23)

- Review of every mode from simulation to sensitivity: `docs/PROJECT_REVIEW_2026-12-23.md`.
- PI review 2 (accepted; tagging reads the emulated event), all four chains on the whole-event engine against the old one: `docs/WHOLE_EVENT_CHAINS_2026-12-23.md`.
- New-physics reach and literature inputs per mode, Bs→φγ first: `docs/NEW_PHYSICS_REVIEW_2026-12-23.md`.
- Bs→φγ decay-time resolution, 1k pilot: `docs/PHIGAMMA_DECAY_TIME_2026-12-23.md`, `studies/phigamma/`.
- Bs→φγ Stage 1 chain (candidates, truth, decay times, six emulated designs): `docs/BS2PHIGAMMA_CHAIN_2026-12-23.md`,
  `config/bs2phigamma_reco_v6.json`, `analysis/studies/bs2phigamma_reco.py`, `docs/data/bs2phigamma_chain_20261223.json`.
- Bs→φγ b-hadron origin of the selected background (prepared, not run): `docs/BS2PHIGAMMA_BACKGROUND_ANCESTRY_RUN_2026-12-25.md`,
  `studies/phigamma/background_ancestry.py`.
- Bs→φη and φπ⁰ under Bs→φγ with a π⁰/η veto, three designs (prepared, not run): `docs/BS2PHIGAMMA_NEUTRAL_VETO_RUN_2026-12-25.md`,
  `config/studies/bs2phigamma_neutral_veto_20261225.yaml`, `studies/phigamma/neutral_veto.py`.
- Bs→φγ projection of S, C, A_ΔΓ per design, no background: `docs/BS2PHIGAMMA_CP_PROJECTION_2026-12-23.md`,
  `studies/phigamma/cp_projection.py`, `docs/data/bs2phigamma_cp_projection_20261223.json`.
- Bs→φγ background rejection: fast preselection, BDT variable groups, cost of the full Z→bb̄ pass: `docs/BS2PHIGAMMA_BDT_WORKFLOW_2026-12-23.md`,
  `config/bs2phigamma_reco_v7.json`, `studies/phigamma/bdt_group_study.py`, `docs/data/bs2phigamma_{bdt_groups,preselection_timing}_20261223.json` (stand-in background, superseded by the next line).
- Bs→φγ BDT on 10M Z→bb̄ events and 100k signal decays, with and without decay length: `docs/BS2PHIGAMMA_BDT_2026-12-24.md`,
  `config/studies/bs2phigamma_v7_100k_20261224.yaml`, `studies/phigamma/train_phigamma_bdt.py`, `studies/phigamma/bdt_survivors.py`, `docs/data/bs2phigamma_bdt_20261224.json`.
- Bs→φγ BDT on the full Z→bb̄ sample, φ window, kaon ID, signal efficiency per design: `docs/BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md`,
  `studies/phigamma/{apply_phigamma_bdt,full_zbb_background,bdt_design_dependence}.py`.
- Bs→φγ background per emulated design, 10M Z→bb̄ each: `docs/BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md`, `studies/phigamma/design_background.py`.
- Standard detector table: `config/calo_designs_v4.json`. All four chains run on it with `config/*_reco_v6.json` and
  `config/b2gammagamma_reco_v6_calo.json` (`analysis/emulation/README.md`).
- f(Λb) = 0.084 yields: `config/studies/lbgamma_v5_flb0084.yaml`, `docs/data/lbgamma_v5_flb0084_yields_20261223.json`.
- α_γ toys with f(Λb) = 0.084: `docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md`, `docs/data/lb_alpha_gamma_toys_flb0084_20261223.json`.
- σ(α_γ) against the mass resolution per design (same note): `docs/data/lb_alpha_vs_mass_resolution_20261223.json`.
- Code review fixes and corrected numbers (γγ, B⁺→ℓνγ, batch tools): `docs/CODE_REVIEW_FIXES_2026-12-24.md`.
- γγ without the light-flavour training events: `docs/data/gg_sm_reach_20261224.json` (current).
- γγ with the corrected Z→bb̄ weight: `docs/data/gg_sm_reach_20261223.json`,
  `docs/data/gg_pi0pi0_requirement_slicefix_20261223.json` (replaces `gg_pi0pi0_requirement_20261223.json`; both superseded by the 20261224 files).
- Package: `analysis/emulation/README.md`. Table v4 against v3, and the PI decision for v4: `docs/CALO_V4_REVIEW.md`.
- B0 -> pi0 pi0 rejection needed per B0 -> gamma gamma branching fraction:
  `studies/calo_designs/gg_pi0pi0_requirement.py`, `docs/data/gg_pi0pi0_requirement_20261223.json`.

## B0/Bs -> gamma gamma feasibility and backgrounds (2026-12-10/12)

- Frozen all-flavour reach and full method: `docs/GG_B0_BS_GAMMAGAMMA_STUDY.md`,
  `docs/data/gg_sm_reach_20261212.json`, the all-flavour model
  `docs/data/gg_flavour_bdt_20261212.json`, and the `Bq->gamma gamma` page.
  The 2026-12-10 Zbb-only reach is historical.
- E3 analytic response and E5 simultaneous-fit pilots:
  `docs/data/gg_detector_response_20261212.json`,
  `docs/data/gg_simultaneous_fit_20261212.json`, and the standalone
  `gg_systematics.html` page.
- Prepared feed-down/specific-background execution plan:
  `docs/agents/GG_FEEDDOWN_BACKGROUND_PLAN.md` with machine-readable
  `docs/data/gg_background_plan_20261212.json`; the 1k MVA pilot is
  `config/studies/b2gammagamma_v5_mva_pilot.yaml` (validated with the
  study driver, not executed). The five missing 100k neutral Stage-0 modes
  require PI approval before generation.
- Complete step-by-step summary and sensitivity page: `b2gg_study.html`
  (source `tools/radiative_site/gg_full_study_page.py`), combining the frozen
  answer with E3/E5, BG-1, the explicit tag and the BF-ratio projection.
- E4 exact test-only selection validation: `docs/data/gg_test_split_validation_20261211.json`;
  E2 mass-only pilot: `docs/data/gg_feeddown_pilot_20261211.json`.
- BG-1 background decomposition and explicit tag:
  `docs/data/gg_background_decomposition_20261212.json`,
  `docs/data/gg_flavour_tag_background_20261212.json`,
  `docs/data/gg_btag_reach_20261212.json`; frozen BF-ratio and lambda-ratio
  projection in `docs/data/gg_flavour_ratio_20261212.json`.
- Staged B2gg Stage-1 checkpoint (2026-12-18): frozen six-design table
  `config/gg_calo_designs_frozen_20261218.json`, container-emulated
  Stage-1 v6 configs `config/b2gammagamma_reco_v6_container.json` and
  `config/bd2gammagamma_reco_v6_container.json`, proposed truth-blind
  preselection `config/gg_preselection_v1.json`, review note
  `docs/GG_STAGE1_PRESELECTION_REVIEW_2026-12-18.md`, bounded scan
  `docs/data/gg_preselection_20261218.json`, and 1k integration validation
  `docs/data/gg_stage1_v6_validation_20261218.json`. The production rerun
  and retrained BDT are pending PI review of the cut definition.

## Historical v3/v4 entries (superseded by v5; kept for provenance)

The remainder of this index describes the v3 and v4 campaigns. Their notes
and howtos now live under `docs/archive/` and `howto/archive/`.

Current photon-pointing handoff: [2026-10-05 checkpoint](../archive/v4/PHOTON_POINTING_CHECKPOINT_2026-10-05.md)
records the geometry derivation, six-point emulation, existing-tuple joins,
post-BDT four-sample application and remaining work. Stage 1 must not be rerun.

| Stage | Active scenario and output | Evidence and next action |
|---|---|---|
| 0: forced generation | Named PHSP and HELAMP decay files in `evtgen/`; EDM4hep inputs under `outputs/delphes/` or the recorded EOS paths | `howto/delphes_production.md`; validate a new decay chain before full production. |
| 1: direct v3 | `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage1_v3_my_run/` | `howto/stage1.md`; three existing ROOT basenames lack `_v3`, so use full paths and do not rename inputs used by Stage 2. New outputs use `_stage1_v3.root`. |
| 1: inclusive Zbb v3 | `.../zbb_full_condor/native_batch_3d_activity_v3/p8_ee_Zbb_ecm91/` | `studies/reconstruction/catalog_condor_zbb_chunks.py`; frozen 1,028/1,200 valid chunk snapshot at `outputs/analysis/studies/stage2_v3_incremental_20261002/catalogs/20261003_1028chunks.json`. Refresh as jobs finish. |
| 2: active v3 | `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/stage2_v3_incremental/` | `howto/stage2.md`; default is Λ⁰ ±12.5 MeV, Λb energy ≥10.5 GeV, no photon veto. Preparation, training, test projection and the PI plots cover all 1,028 frozen chunks; see `docs/archive/v3/STAGE2_V3_BDT_REVIEW_2026-10-03.md`. No BDT score is adopted yet. |
| 2: refreshed peak scan v3 | 1,091/1,200 validated Zbb chunks, new model and provisional 5.4–5.9 GeV peak objective | [PI review](../archive/v3/STAGE2_V3_BDT_PEAK_REVIEW_2026-10-04.md), figures and frozen scan data. The independent-test central purity is 32.3% in the peak at the validation-fixed score; no new score is adopted yet. |
| 0–2: Λη and Λπ⁰ physics backgrounds v3 | 100k events per HELAMP mode, one-photon Stage 1 v3 and frozen 1,091-chunk BDT score | [PI review](../archive/v3/STAGE2_V3_PSEUDOSCALAR_BACKGROUNDS_2026-10-04.md), [reproduction guide](../../howto/archive/v3/v3_pseudoscalar_backgrounds_100k.md), figures and [study manifest](../data/stage2_v3_pseudoscalar_100k_bdt1091peak/study_manifest.json). The forced-mode peak estimates are separate from inclusive Zbb pending overlap review. |
| 1–2: inclusive Zcc/Zss v3 | 1,200/1,200 valid chunks per flavour; 499,786,495 Zcc and 499,842,440 Zss processed input events; fixed 1,091-chunk BDT | [PI review and linear mass/angle plots](../archive/v3/STAGE2_V3_ZCC_ZSS_AND_VETO_REVIEW_2026-10-04.md), [full processing recipe](../../howto/archive/v3/v3_zcc_zss_full_processing.md), [veto plot recipe](../../howto/archive/v3/v3_post_bdt_veto_sequence.md), [Zcc and Zss summaries](../data/stage2_v3_zcc_zss_1200). Zss uses the 15.6% down-type average as a named branching scenario. |
| 2: Zss ancestry after v3 BDT | Same full 1,200-chunk Zss score and paired Armenteros/π⁰/η sequence | [Truth-origin PI review](../archive/v3/STAGE2_V3_ZSS_ANCESTRY_ARMENTEROS_2026-10-04.md), [reproduction guide](../../howto/archive/v3/v3_zss_ancestry_armenteros.md), raw-count figures and JSON. The broad box removes 242/273 K⁰S fakes, while true Λ pairs dominate the survivors. |
| 2: Zss displacement scan after v3 BDT | Same frozen signal/Zbb/Zcc/Zss and veto sequence; reconstructed Λ impact-parameter significance | [Paired PI review and figures](../archive/v3/STAGE2_V3_DISPLACEMENT_ZSS_2026-10-04.md), [reproduction guide](../../howto/archive/v3/v3_displacement_zss.md), [frozen scan](../data/stage2_v3_displacement_zss_1091peak/displacement_scan.json). Threshold 5 retains 65.8% of signal and 25.7% of Zss peak rows; exploratory only. |
| 2: three-flavour BDT feature comparison | Same v3 offline selection and frozen 1,091-chunk BDT; 1,091 Zbb, 1,200 Zcc and 1,200 Zss shards | [PI review and 12 figures](../archive/v3/STAGE2_V3_FLAVOUR_FEATURES_2026-10-04.md), [streaming recipe](../../howto/archive/v3/v3_flavour_feature_comparison.md), [raw histogram JSON](../data/stage2_v3_flavour_features_1091peak/flavour_feature_comparison.json). Final projected peak is 69.4% Zss among inclusive backgrounds; compare a mixed model and Λ-d0 feature by held-out ablation. |
| 2: three-flavour BDT score and Λ-IP alternative | Same Zbb-trained v3 model; corrected S/√(S+Zbb+Zcc+Zss) peak objective after Armenteros. Validation scores: 0.985562 without IP; 0.981096 with reconstructed Λ IP significance ≥5 added offline | [Corrected PI review and figures](../archive/v3/STAGE2_V3_THREE_FLAVOUR_SCORE_REOPTIMIZATION_2026-10-04.md), [PI deck](../../presentations/v3_analysis_review_20261004/v3_analysis_review_20261004.pdf), [reproduction guide](../../howto/archive/v3/v3_three_flavour_score_reoptimization.md), [new scan/PHSP/stack outputs](../data/stage2_v3_three_flavour_splusb_d0sig5_1091peak). Held-out central FoM 174.5→217.1 for the added-IP alternative; PHSP acceptance 16.05%→11.88%. Both scores remain proposals; historical S/√B scan is superseded. |
| 0–2: photon pointing input and geometry audit | Existing Physics signal schemas and first 200 Λη Physics Stage 0 events; no Stage 1 rerun | [Field audit, geometry results and figure](../archive/v3/STAGE2_V3_PHOTON_POINTING_INPUT_AUDIT_2026-10-05.md), [200-event recipe](../../howto/archive/v3/v3_photon_pointing_geometry.md). All 4,472 hit positions support a 2,250 mm barrel radius and endcaps at ±2,500 mm. True photon vectors need a Stage 0 join before a conditional 1 mrad rejection study. |
| 0: offline photon pointing response pilot | First 200 Physics signal Stage 0 events, effective annular ECAL, six angular resolutions, no Stage 1 rerun | [Pilot review and figure](../archive/v3/STAGE2_V3_PHOTON_POINTING_PILOT_2026-10-05.md), [commands](../../howto/archive/v3/v3_photon_pointing_geometry.md#pointing-resolution-pilot). Effective endcap inner radius 249.554 mm. Direct-photon median IP is already 18.3 mm at zero angular smearing with the current predicted-hit method, versus 0.42 mm for truth lines; position response requires review before interpreting a 1 mrad Zss-rejection study. |
| 2–3: PHSP angle response at refreshed score | 100k PHSP events, existing Stage 1 v3 tuple, 1,091-chunk BDT with optional post-BDT Armenteros proposal | [PI review](../archive/v3/STAGE2_V3_PHSP_ANGLE_BDT1091_REVIEW_2026-10-04.md), [guide](../../howto/archive/v3/v3_phsp_angle_acceptance.md), response JSON/CSV and figures. The BDT-only direct efficiency is 35.99% of generated decays; the box proposal gives 26.32%. |
| 2: post-BDT K⁰S study | Same frozen 1,028-chunk model and score ≥0.9787055254 | `docs/archive/v3/STAGE2_V3_ARMENTEROS_REVIEW_2026-10-03.md` and `howto/archive/v3/v3_post_bdt_armenteros.md`; a proposed Armenteros box suppresses K⁰S pairs with about 20% signal loss. It is not an adopted reference cut. |
| 2–3: PHSP angle response v3 | 100k PHSP events, existing Stage 1 v3 tuple, frozen 1,028-chunk BDT score | [PI review](../archive/v3/STAGE2_V3_PHSP_ANGLE_REVIEW_2026-10-04.md), [reproduction guide](../../howto/archive/v3/v3_phsp_angle_acceptance.md), and linked plots/fit response; 100,007 generated direct decays, 26,429 unique direct decays after the BDT. This response applies to this fixed-score scenario. |
| 2–3: PHSP angle after Armenteros proposal | Same 100k PHSP sample and frozen BDT plus the reconstructed broad box | [PI review](../archive/v3/STAGE2_V3_PHSP_ARMENTEROS_ANGLE_REVIEW_2026-10-04.md) and [reproduction guide](../../howto/archive/v3/v3_phsp_armenteros_acceptance.md); 20,149 unique direct decays survive and the angular retention varies strongly. The veto remains a proposal. |
| Historical v2 | `config/lb_stage1_v2_samples.json`, v2 ROOT and Parquet outputs | `docs/archive/v2/STAGE1_V2_FULL_REPROCESS_REVIEW_2026-10-01.md`; retain for paired historical comparison. |
| Historical BDT/NN | `docs/BDT_WORKFLOW.md`, `docs/archive/v2/NN_REVIEW_2026-09-29.md` | Separate older reconstruction and feature scenarios; do not mix with v3 yields. |

The 1,028-chunk catalog covers 376,723,929 processed Zbb input events and
4,710,435 candidate-bearing Stage 1 output events. It has one ROOT schema,
no invalid chunks, and 172 missing job IDs. The Stage 2 summary records
1,060,544 selected nonmatched Zbb candidates and 54,872 selected direct
signal candidates from 100,000 forced Physics events. Earlier catalog reviews remain
valid for their frozen subsets.

The current XGBoost scan and later Zcc/Zss mixture gates are in
`docs/agents/BDT_ITERATIONS.md`.

## v4 photon pointing reprocessing

- [Reprocessing and offline hypotheses](../../howto/archive/v4/stage1_v4_photon_pointing.md).
- [Paired validation review](../archive/v4/STAGE1_V4_POINTING_REVIEW_2026-10-05.md).
- [10k signal pointing-resolution validation](../archive/v4/STAGE1_V4_POINTING_SIGNAL_STAT_VALIDATION_2026-10-05.md): 10,000 Stage-0 Physics signal events, 5,604 direct candidates; compares the near-zero reco baseline, generated signal line, and 0.1–2 mrad scans under reco-projected and ideal truth-ray hit anchors.

## v4 photon pointing reprocessing preparation (2026-10-05)

- v4 Stage 1 logic, point resolution emulation and signal pilot: [howto](../../howto/archive/v4/stage1_v4_photon_pointing.md), [review](../archive/v4/STAGE1_V4_POINTING_REVIEW_2026-10-05.md).
- Zbb/Zcc/Zss v4 job set passes check-only with `group_u_FCC.local_gen` (no submission yet).
- Five merged 100k forced inputs are ready; Lambda pi0 PHSP merged file remains missing. Inventory and rerun commands are in the v4 howto.
- [PI slide deck](../../presentations/stage1_v4_pointing_20261005/stage1_v4_pointing_20261005.pdf).

- [v4 job preparation and 100k mode inventory](../archive/v4/STAGE1_V4_POINTING_JOBS_2026-10-05.md).

## v5 flavour-tagging development

- Stage 1 starts from v4 and adds Weaver event-jet scores plus candidate-aligned
  nearest-jet and other-jet score vectors. A known energy gate is applied
  before truth annotation/inference; the first iteration remains diagnostic:
  no tag cut, reconstructed PV supplied to the impact-parameter features, and
  candidate daughters not yet removed before clustering.
- Implementation and bounded-run recipe:
  [v5 flavour-tagging handoff](../../howto/stage1_v5_flavour_tagging.md).
- Saved event and candidate FT variables:
  [v5 FT variable dictionary](../STAGE1_V5_FLAVTAG_VARIABLES.md); signal and
  Condor check-only evidence:
  [v5 pilot review](../STAGE1_V5_FLAVTAG_SIGNAL_PILOT_2026-10-05.md).
- The six-file Zbb/Zcc/Zss comparison found strong opposite-jet B/C/S
  separation and 0/36 selected Zss events above an other-jet B score of 0.8
  while retaining 506/572 direct signal events. This remains a low-statistics
  proposal; see the [v5 Z-flavour review](../STAGE1_V5_ZFLAVOUR_PILOT_2026-10-06.md).
- The ±0.15 GeV raw-pair mass prefilter trial retained 56.6% of shared-window
  candidates on 200 signal events and is rejected. No production jobs have
  been submitted; the local Zss pilot does not establish an inclusive rejection
  efficiency.
- A 1,000-event signal pilot validates saved and flattened score branches:
  627 candidates, 572 truth matched; in the shared mass/energy region the raw
  other-jet b score retains 88.5% of matched signal at score ≥0.8. This is
  signal-only. No v5 Condor jobs have been submitted.
