# Radiative b decays at FCC-ee

Simulation, reconstruction and sensitivity studies of radiative and related rare b-hadron decays at the Z pole
(6×10¹² Z), for several electromagnetic calorimeters. The study started with Λb→Λγ, which gives the repository its name.

- **Results, plots and explanations:** <https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/>
- **How to run things:** [`docs/REPOSITORY_GUIDE.md`](docs/REPOSITORY_GUIDE.md); rules and review gates: [`docs/ANALYSIS_WORKFLOW.md`](docs/ANALYSIS_WORKFLOW.md), [`AGENTS.md`](AGENTS.md)
- **Calorimeter emulation of the whole event:** [`analysis/emulation/README.md`](analysis/emulation/README.md)
- **Every study and its frozen files:** [`docs/agents/STUDY_INDEX.md`](docs/agents/STUDY_INDEX.md)
- **Code review of December 2026 and corrected numbers:** [`docs/CODE_REVIEW_FIXES_2026-12-24.md`](docs/CODE_REVIEW_FIXES_2026-12-24.md)

## Status per decay

All numbers are expectations from simulation, not measurements. "Reference" is our IDEA detector card.

| Decay | Decay file (`evtgen/`) | Stage 1 module (`analysis/studies/`) and config (`config/`) | Result so far | Note and frozen numbers | Missing |
|---|---|---|---|---|---|
| Λb→Λγ | `Lb2LambdaGamma_trpol.dec` | `analysis_preselection_v5.py`, `lb_reco_v6.json` | σ(α_γ) = 0.0047, or 0.0049 with the Λη yield free, for f(Λb) = 0.084 | [note](docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md), [data](docs/data/lb_alpha_gamma_toys_flb0084_20261223.json) | larger background samples |
| Bs→φγ | `Bs2PhiGamma.dec` | `analysis_preselection_bs2phigamma.py`, `bs2phigamma_reco_v7.json` | σ(S) = 0.0023 **without background**. A BDT without decay length keeps 2×10⁻⁵ of Z→bb̄ at 95% signal (10M events). On the full sample σ(S) grows by 1.5 at 90% signal, 1.3 with a ±10 MeV φ window | [CP note](docs/BS2PHIGAMMA_CP_PROJECTION_2026-12-23.md), [data](docs/data/bs2phigamma_cp_projection_20261223.json); [BDT note](docs/BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md), [data](docs/data/bs2phigamma_bdt_full_zbb_20261224.json) | background per design, final fit |
| B⁰, Bs→γγ | `Bd2GammaGammaPHSP.dec`, `Bs2GammaGammaPHSP.dec` | `analysis_preselection_b2gammagamma.py`, `b2gammagamma_reco_v6_calo.json` | B⁰ significance at the SM rate: 6.4 reference, 5.6 CLD, 29.9 crystal, 40.0 best | [note](docs/GG_B0_BS_GAMMAGAMMA_STUDY.md), [data](docs/data/gg_sm_reach_20261224.json) | detector and background-shape uncertainties; approval of the π⁰/η veto |
| B⁰, Bs→K*⁰γ | `Bd2KstGamma.dec`, `Bs2KstGamma.dec` | `analysis_preselection_bkstgamma.py`, `bkstgamma_reco_v6.json` | projections for 6×10¹² Z | [note](docs/RADIATIVE_FLAVOUR_PROGRAMME.md), [data](docs/data/kstar_teraz_projection.json) | cuts, light-flavour background, fit per calorimeter |
| Bs, B⁰→μμγ | `Bs2MuMuGammaPHSP.dec`, `Bd2MuMuGammaPHSP.dec` | `analysis_preselection_bs2mumugamma.py`, `bs2mumugamma_reco_v6.json` | BDT trained, no final number | [note](docs/BS2MUMUGAMMA_V5_PILOT_2026-11-29.md), [data](docs/data/mode_bdt_mumu_20261205.json) | working point, sensitivity |
| B⁺→ℓ⁺νγ | `Bplus2eNuGammaPHSP.dec`, `Bplus2muNuGammaPHSP.dec` | own code, `studies/bplus_lnugamma/` | rate to 3.2% (e) and 2.3% (μ) if the background shapes are known exactly; about 100% with today's simulated background | [note](docs/BPLUS_LNUGAMMA_FINAL_2026-12-13.md), [data](docs/data/bplus_lnugamma_combined_fit_20261224.json) | background shape from data or much more simulation |
| B→πℓℓ | `Bu2Pi*.dec`, `Bd2Pi0*.dec` | none | rough estimate from generated decays | [plan](docs/B2PILL_STUDY_PLAN_2026-12-06.md), [data](docs/data/b2pill_cp_sensitivity_20261207.json) | reconstruction, background |

No decay yet has signal, background, BDT and vetoes all evaluated in the emulated calorimeter.

## Setting up a fresh clone

```bash
bash scripts/build_fccanalyses.sh 8    # clones and builds FCCAnalyses at the pinned commit
bash scripts/bootstrap_analysis_env.sh # Python environment for plots, fits and BDTs (needs CVMFS)
```

The simulated samples are on CERN EOS and need a CERN account. Cards and decay tables are in git.

The pinned commit is not on GitHub; it is stored in [`tools/fccanalyses/`](tools/fccanalyses/README.md).

## Main workflows

| Task | Entry point | Guide |
|---|---|---|
| **Study a decay mode through the nominal v5 chain (generation → yields)** | `scripts/fccstudy.py`, `config/studies/*.yaml` | [`docs/agents/DECAY_STUDY_WORKFLOW.md`](docs/agents/DECAY_STUDY_WORKFLOW.md), [`docs/agents/V5_NOMINAL_CHAIN.md`](docs/agents/V5_NOMINAL_CHAIN.md) |
| Run batch jobs on lxplus HTCondor (project-independent) | `tools/lxplus_htcondor/lxhtc.py` | [`tools/lxplus_htcondor/README.md`](tools/lxplus_htcondor/README.md) |
| α_γ sensitivity toys | `rootfit_mh/studies/` | [`rootfit_mh/studies/fccee_v5_shapes/README.md`](rootfit_mh/studies/fccee_v5_shapes/README.md) |
| Generate forced Λb samples | `Snakefile`, `scripts/produce_chunk.sh` | [`README_GEN.md`](README_GEN.md) |
| End-to-end generation, reconstruction, and offline analysis tutorial | [`tutorial/README.md`](tutorial/README.md) | Shell commands and output inspection |
| Reconstruct and preselect Λb candidates | `scripts/run_reco_preselection.sh`, `analysis/studies/lb2lambda_gamma_reco.py` | [`studies/reconstruction/README.md`](studies/reconstruction/README.md) |
| Run the shared v3 Stage 1 reconstruction directly or through native Condor | `analysis/studies/lb2lambda_gamma_reco.py`, `analysis/studies/analysis_preselection_zbb.py` | [`howto/stage1.md`](howto/stage1.md) |
| Apply v3 offline cuts, study vetoes, train and attach the BDT | `studies/reconstruction/prepare_offline_bdt.py`, `train_offline_bdt.py` | [`howto/stage2.md`](howto/stage2.md) |
| Prepare, validate, and submit all Winter2023 Z→bb Condor batches | `studies/reconstruction/split_input_file_list.py`, `scripts/submit_zbb_full_condor.sh` | [`tutorial/README.md`](tutorial/README.md) |
| Make analysis tables, plots, and BDT/NN studies | `studies/reconstruction/`, `scripts/run_bdt_study.sh`, `scripts/run_nn_study.sh` | [`docs/BDT_WORKFLOW.md`](docs/BDT_WORKFLOW.md) |
| Study detector resolution and acceptance | `analysis/studies/resolutions.py`, `analysis/studies/displaced_daughters.py` | [`studies/resolutions/README.md`](studies/resolutions/README.md) |
| Rebuild PI review slides | `presentations/` | [`howto/pi_review_slides.md`](howto/pi_review_slides.md) |

Generated and derived data live under ignored `outputs/`, cached central input
files under ignored `work/`, and build products under ignored `external/`.
The current nominal chain is **v5** (see the study index). The **v3** reconstruction scenario, on which v5 builds, uses
`config/lb_reco_preselection_15mev_45_65_3d.json` and
`config/lb_observables.json`. It applies the fitted Λ⁰ ±15 MeV window,
4.5–6.5 GeV Λγ mass range, configured 3D vertex/displacement cuts, and
same-thrust-hemisphere requirement. Truth is attached after candidate building.
The older `config/lb_reco_preselection_15mev_45_65.json` outputs are a
separate historical scenario. See [the study index](docs/agents/STUDY_INDEX.md)
for current frozen catalogs, prepared outputs, and PI review status.

The older reconstruction in 600 batches is described in
[`howto/archive/zbb_600_batch_reconstruction.md`](howto/archive/zbb_600_batch_reconstruction.md).
