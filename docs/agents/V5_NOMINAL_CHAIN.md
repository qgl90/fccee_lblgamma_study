# v5 nominal chain: what was actually run (reconstructed 2026-11-11)

This note reconstructs, from code, logs, EOS listings and frozen JSON, the
chain that produced the final v5 result (2026-10-06/07): forced Λb modes →
Delphes → Stage 1 v5 → training Parquet → weighted BDT → Stage 2 →
mass–cos θp toy fit for σ(α_γ). It supersedes the v3 "active path" wording in
`STUDY_INDEX.md`, `BDT_ITERATIONS.md`, `howto/stage1.md` and `howto/stage2.md`,
which stop at v3/v4. Older notes remain valid for their own named scenarios.

EOS root below: `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs` (`$EOSOUT`).
Files marked † were untracked until the 2026-11-11 snapshot commit; they are now in git.

## Version lineage of Stage 1

| Version | Change | Config / entry | Status |
|---|---|---|---|
| v1 (implicit) | ±15 MeV Λ, 4.5–6.5 GeV, hemisphere | `lb_reco_preselection_15mev_45_65.json`, `lb2lambda_gamma_reco.py` | historical |
| v2 | 3D flight + activity | `lb_reco_preselection_15mev_45_65_3d.json`, `lb_stage1_v2_samples.json`† | historical |
| v3 | + dual isolation, 4-gen ancestry | same 3D config, `analysis_preselection_zbb.py` | historical (heavily documented) |
| v4 | + photon-pointing branches | `lb2lambda_gamma_reco_v4.py`, `analysis_preselection_zbb_v4.py` | superseded |
| **v5** | + Weaver flavour tagging (2 ee-kt jets, B/C/S/Q/G for assoc./other jet), E(Λb) ≥ 10.5 GeV gate, Λ window ±12.5 MeV | `config/lb_reco_v5_training.json`, `analysis/studies/lb2lambda_gamma_reco_v5.py`, Condor wrapper `analysis_preselection_v5.py` | **nominal** |

## Stage 0 — forced modes (4 × 1M)

Config `config/lbgamma_v5_forced_modes_1m_campaign.yaml`†: 100 chunks × 10k, seed = base + chunk.

| Sample | .dec | Model | Seeds |
|---|---|---|---|
| Lb2LambdaGammaPhysics | `evtgen/Lb2LambdaGamma_trpol.dec` | HELAMP (signal, BDT training) | 72601–72700 |
| Lb2LambdaGamma | `evtgen/Lb2LambdaGamma.dec` | PHSP (acceptance) | 72701–72800 |
| Lb2LambdaEtaPhysics | `evtgen/Lb2LambdaEtaPhysics.dec` | HELAMP, η→γγ | 72801–72900 |
| Lb2LambdaPi0Physics | `evtgen/Lb2LambdaPi0.dec` (sic: HELAMP file) | HELAMP, π⁰→γγ | 72901–73000 |

```bash
scripts/run_lbgamma_physics_1m.sh stage0 --run --executor condor \
  --samples Lb2LambdaGamma,Lb2LambdaGammaPhysics,Lb2LambdaEtaPhysics,Lb2LambdaPi0Physics \
  --chunks $(seq -s, 0 99)
# → scripts/stage0_condor.sub† → condor_stage0_worker.sh† → scripts/produce_chunk.sh
#   (Pythia card cards/p8_ee_Zbb_ecm91_EVTGEN.cmd, Delphes cards/card_IDEA.tcl, key4hep 2023-04-08)
```

Output: `$EOSOUT/stage0_v5_forced_modes_1m_20261006/chunks/<sample>_nev1000000_chunk<N>_IDEA_edm4hep.root`
(400 files, all entry-validated). Manifest:
`docs/data/lbgamma_v5_forced_modes_1m_20261006/study_manifest.json` (its Stage 1 fields are stale).

## Stage 1 v5

Forced modes:
```bash
scripts/run_lbgamma_physics_1m.sh stage1 --run --executor condor --samples <4 above> --chunks 0..99
# → scripts/stage1_v5_condor.sub† → condor_stage1_v5_worker.sh† → fccanalysis run analysis_preselection_v5.py
```
Output `$EOSOUT/stage1_v5_forced_modes_1m_20261006/<sample>_nev1000000_chunk<N>_IDEA_edm4hep/chunk_0.root` (400/400).

Central Winter2023 IDEA samples (no committed submit script; reconstructed from
`external/FCCAnalyses/BatchOutputs/2026-10-06_*`):
```bash
fccanalysis run analysis/studies/analysis_preselection_v5.py \
  --input-glob '/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_<F>_ecm91/events_*.root' \
  --chunks 1200 --comp-group group_u_FCC.local_gen --queue workday --ncpus 4 \
  --output-eos $EOSOUT/<f>_full_condor/stage1_v5_flavtag_20261006 --eos-type eoslhcb
```

| Sample | Chunks | Events processed | Events selected |
|---|---|---|---|
| Zbb | **1163/1200** (37 aborted, never resubmitted) | 423,938,637 | 1,276,067 |
| Zcc | 1200/1200 | 499,786,495 | 1,977,210 |
| Zss | 1200/1200 | 499,842,440 | 2,289,985 |
| Λγ Physics / PHSP / Λη / Λπ⁰ | 100 each | 1,000,000 each | 560,132 / 556,881 / 406,381 / 433,280 |

Counts: `presentations/v5_analysis_strategy_20261007/counts_20261007.json`† (`sum_stage1_v5_counters.py`).
Zud/Zdd and Zuu were **not** processed. Missing Zbb IDs: 2 24 54 93 103 112 117 126 133 134 142 173 207 208 213 227 290 297 321 324 326 365 391 418 429 507 508 532 536 550 554 556 596 599 632 653 680.

## Stage 2 v5 — training Parquet, BDT, scoring

1. **Training Parquet** — `scripts/make_v5_training_parquet_queue.py`† → `condor_v5_training_parquet.sub`† →
   `extract_v5_chunk_rdf.py`† + `flatten_v5_snapshot_to_parquet.py`† →
   `$EOSOUT/stage1_v5_training_parquet_20261007/{signal,zbb,zcc,zss}/` (signal = Physics only; 100/1155/1185/1196 shards).
2. **Training** — `prepare_v5_bdt_training_from_parquet.py --all-files`† then `train_v5_weighted_bdt.py`†:
   XGBoost, 900 trees, depth 3, lr 0.04; event-hash split 30/35/35 (seed 314159); truth-matched Physics signal vs
   non-matched Zbb+Zcc+Zss with physical weights `N_Z·B_k/Σ eventsProcessed`, classes balanced. 27 features
   (`audit_v5_bdt_features.py:FEATURES`†, `v5_bdt_feature_schema.json.in`†); no mass/angle; test AUC 0.99976.
   **Frozen model (only surviving copy):** `$EOSOUT/stage2_v5_bdt0p4_20261007/model/` (`v5_weighted_bdt_all27.json`,
   `v5_weighted_bdt_rbdt.root`, `SHA256SUMS`, `training_summary.json`).
3. **Scoring / storage filter** — `howto/stage2_v5_bdt_filter.md`; `make_v5_stage2_queue.py`† → `condor_v5_stage2.sub`† →
   `stage2_v5_filter.py`†; keeps events with any candidate score > 0.4 (storage cut only), adds `v5_bdt_score`,
   `v5_bdt_split`. Output `$EOSOUT/stage2_v5_bdt0p4_20261007/<sample>/` for all 7 samples.
   (`STAGE2_V5_BDT_PRODUCTION.md` describes `run_v5_stage2_production.py`, which was *not* the production path.)
4. **Working point** — `scan_v5_stage2_fom.py`† via `v5_stage2_tables.py`†: maximise S/√(S+Bbb+Bcc+Bss) in
   5.4–5.9 GeV on validation, quote on test; species with <3 raw MC rows floored at 3×weight.
   **Chosen scenario `lambda3_arm_narrow`:** BDT > 0.9968377, |m(pπ)−m_Λ| ≤ 3 MeV, narrow Armenteros K⁰S veto
   (`config/lb_armenteros_study.json`†). Alternatives: `baseline`, `lambda3`, `lambda3_arm_broad`, `+pi0`, `+pi0eta`.

Normalisation (`config/stage1_v5_weighted_comparison.json`†): N_Z = 6e12, B(Zbb/cc/ss) = 0.15/0.1203/0.156,
signal numerator N_Z·B(bb)·2·f_Λb(0.10)·B(Λγ)(7.1e-6)·B(Λ→pπ)(0.639) = 816,642; Λη 9.3e-6×0.3936; Λπ⁰ 1.58e-8×0.988
(`config/v3_pseudoscalar_branching_scenarios.json`).

**Expected yields, `lambda3_arm_narrow`, test partition, 5.4–5.9 GeV**
(`presentations/v5_analysis_strategy_20261007/fom_scan_20261007.json` → `scenarios.lambda3_arm_narrow.chosen_on_validation`):

| | Signal | Zbb | Zcc | Zss | Λη | Λπ⁰ |
|---|---|---|---|---|---|---|
| Expected | 328,223 | 91,002 | 12,362 | 5,341 (floor 16,024) | 22,708 | 179 |
| Raw MC rows | 140,222 | 15 | 3 | **1** | 53,934 | 99,853 |

Signal efficiency per generated decay 0.402; test FoM 490.6 (conservative), 478.5 with feed-down.
In the 4.7–6.5 GeV fit range: S 334,330; Zbb 591,238; Zcc 24,747; Zss 45,465; Λη 91,173; Λπ⁰ 441
(`rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/fit_inputs_summary.json`†).

## Sensitivity — mass × cos θp toy fit

Code: RooFit macro `rootfit_mh/Lb2LGamma.C` + `dGoverdctPSigPdf.cxx/.h` supplied by Marie-Hélène (renamed from
their "(1)" download names; unmodified except nData/nToys/seed in work copies), driven by `rootfit_mh/studies/`† (README there has the full recipe).
Model: 2D unbinned, signal DSCB × (1 − α_γ α_Λ cos θp)·ε_Legendre4(PHSP); single combinatorial
exponential × poly4 (shape from score > 0.9); Λη feed-down only in `toys_with_feeddown.py`.

```bash
cd rootfit_mh/studies/fccee_v5_shapes
python acceptance_by_stage.py
python derive_fit_inputs.py --signal-model dscb --bkg-angle-score-cut 0.9 --alpha-gen 0.82 \
  --output-dir out_score0p99684_dscb_bkgangle0p9_alpha0p82
../run_fccee_toys.sh <inputdir> <outdir> 32 2 32 && python ../analyze_toys.py ...
python derive_feeddown_template.py && python toys_with_feeddown.py --toys 128 --per-job 4
```

**Result (talk `presentation/main.tex`, copy in `presentations/v5_sensitivity_talk_20261007/`†):**
σ(α_γ) = **0.0042** at α_γ = 0.82 (64 toys, pull width 1.06 ± 0.09); 0.0040–0.0044 over α_γ ∈ [0,1];
σ√k ≈ 0.0042 scaling with dataset fraction k; ignoring Λη biases α_γ by −0.050, floating f_η gives 0.0044.

**Update 2026-12-24:** these values use f(Λb) = 0.10; with f(Λb) = 0.084 (PI decision, 2026-12-23) it is 0.0047, or 0.0049 with f_η free: `docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md`.

## Rerunning and checking

- Recompute the final yields from the frozen EOS Stage 2 outputs (matches the published numbers exactly):
  `env -u PYTHONPATH -u PYTHONHOME myenv/bin/python scripts/fccstudy.py config/studies/lbgamma_v5_production.yaml yields --workers 32`
- Whole chain on 1k-event samples: `config/studies/lbgamma_v5_smoke.yaml` (`plan`, `stage0|stage1|stage2 local -j N`, `yields`),
  verified 2026-11-11 (~2 min Stage 0, ~6 min Stage 1, ~1.5 min Stage 2 on 40 cores).
- New modes / samples: `docs/agents/DECAY_STUDY_WORKFLOW.md`, skill `fcc-decay-study`.
- Not yet re-run: the 64 σ(α_γ) toys (outputs lost from `/tmp`); retraining the BDT.

## Open issues found during the reconstruction

- **Reproducibility:** toy outputs, training Parquet assembly, table cache and the original model dir were in node-local
  `/tmp` and are gone; slides cannot be rebuilt without re-running toys. All † files are untracked.
- **Statistics:** Zcc/Zss peak yields rest on 3 and 1 raw MC rows; Zbb is 1163/1200.
- **Fit model:** same PDF generates and fits (no mis-modelling test); no Λπ⁰, no Λb→Σ⁰γ component, no cos θp
  resolution, Λb/anti-Λb merged, no systematics. α_Λ = 0.754 hard-coded in the PDF while the generator
  `.dec` files use 0.642 — check which value the closure test (0.850 vs expected 0.852) assumes.
- **Generation:** `Lb2LambdaGamma.dec` (PHSP) redefines the global Λ→pπ without an alias. Also `card_IDEA.tcl` fixes
  `RandomSeed 123`, so all chunks share the Delphes seed.
- **Stale docs:** `howto/stage1_v5_flavour_tagging.md` ("does not submit jobs"), the v5 deck line
  401 ("Zbb complete, 1200 chunks"), `config/lb_bdt_features_v5_flavtag.json` (26 cols ≠ 27 trained).

## Photon-energy-resolution scenarios (next step)

The ECAL term enters **only** in Delphes: `cards/card_IDEA.tcl` l.556–560,
σ_E = √((0.005E)² + (0.03√E)² + 0.002²); photon efficiency 0 for E < 2 GeV.
No offline energy smearing exists. Consequences:
- Forced modes: copy the card under a named scenario, rerun Stage 0 → Stage 1 v5 → Stage 2 (frozen model) → fit inputs.
- Central Zqq cannot be re-Delphes'd (no HepMC). Options: private Zqq production with the new card, or
  offline per-photon extra smearing from stored reco/MC energies (degrade-only; cannot recover events lost at the
  Stage 1 4.5–6.5 GeV window or the 10.5 GeV energy gate — would require a looser Stage 1).
