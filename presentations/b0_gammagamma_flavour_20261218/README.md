# B0/Bs -> gamma gamma: all-flavour BDT, BF-ratio precision, discriminant ranking and bounded calorimeter scan (2026-12-18)

## Scope

Snapshot update of the 2026-12-12 all-flavour BDT deck. It keeps the frozen
reach numbers and adds method-detail frames on production normalisation,
detector geometry/response parameters, all 25 BDT inputs, BDT setup variants,
likelihood/toy definitions and $B^0\to\pi^0\pi^0$ normalisation/rejection.
This deck remains presentation material: it is not a new fit or a new frozen
selection.

The prior snapshots remain at
`presentations/b0_gammagamma_flavour_20261212/` and the 22-frame review at
`presentations/b0_gammagamma_feasibility_20261211/`.

## Slide set (38 frames total)

- **Frames 3-5**: Tera-Z production and SM branching fractions; geometry
  configurations ($R=2250$ mm, $|z|=2500$ mm, $|\eta|\le3.0$ for v3; exact
  ALFA/GRAiNITA card $R=2200$, $|z|=2400$ mm, $|\eta|\le2.4$); request
  parameters and emulation caveats.
- **Frames 6-8**: definitions of all 25 BDT inputs and the ten Weaver
  flavour-tag scores.
- **Frames 9-11**: training composition, per-flavour rejection, old Zbb-only
  versus all-flavour matched-efficiency comparison and per-design BDT cuts.
- **Frames 12-14**: bounded 25-input group ablation, single-group AUC and the
  thrust/energy-asymmetry limits. Inputs are 4 signal files per sample and 40
  nominal-IDEA Zbb files: 147,233 candidates, 3,332 test signal and 69,895
  test Zbb. Baseline test AUC 0.99991; Zbb kept at 70% signal 0.0014%.
  Removing flavour tagging costs most (0.0129%), then energy/kinematics and
  isolation (0.0072%); removing Z closure or both thrust angles leaves 0.0014%
  at rounding. No mass input.
- **Frames 15-17**: likelihood, $Z_q$ and profile-likelihood UL definitions;
  selected SM and background-only toy fits; 500 SM + 500 background-only toy
  ensemble. The toys use historical Zbb-only `best` templates; the current
  all-flavour reach is Asimov-only.
- **Frames 18-19**: bounded 1k Bs + 1k B0 truth-container scan. Angular
  response fixed at 0.5 mrad, pointing off. Tower `merge_size`
  0.005/0.020/0.040 and energy-resolution scale 0.5/1/2. Bs/B0 width ranges
  22.6-80.2 / 21.7-77.0 MeV; granularity alone shifts width by only a few MeV.
  This is a prompt-signal response check, not a background or sensitivity fit.
- **Frames 21-24**: expected yields at all frozen working points;
  $B^0\to\pi^0\pi^0$ normalisation and fixed treatment; measured named-veto
  factors and yield scaling; $\pi^0\pi^0$ rejection stress test (removing it
  raises $Z(B^0)$ by only $+0.25$ to $+0.60$; full $\pi^0\pi^0=0$ metrics,
  expected yields at $6\times10^{12}$/$10^{13}$ Z and MC reach are in the
  adjacent frame).
- **Frames 31-37 (appended 2026-12-18)**: post-BDT $Z\to b\bar b$ diagnostics:
  expected yields at $10^{13}$ Z and fit precision; BDT efficiency curves for
  all five classes; truth ancestry and merged-cluster photon links (153
  central high-BDT candidates); expected mass spectrum and cone isolation;
  reflection on MC statistics and the 10x truth-filtered campaign; frame 37
  gives the completed campaign results (220/220 chunks). The reproduction
  frame is now frame 38.

## Figures copied into this snapshot

| Figure | Source | SHA-256 |
|---|---|---|
| `gg_flavour_bdt_20261212.png` | `studies/mva/figures/gg_flavour_bdt_20261212.png` | `14b9366b0a50a4073264c2de98c6a57d67ad525963adb2ffab2887faeda929f3` |
| `gg_flavour_reach_20261212.png` | `studies/calo_designs/figures/gg_flavour_reach_20261212.png` | `b34feb4ff67f30f3f084588c3a6514ec6be4215c5edb3486ecc62ef8e0c04dee` |
| `gg_flavour_ratio_20261212.png` | `studies/calo_designs/figures/gg_flavour_ratio_20261212.png` | `816f9a172fafa7cfa5e654b5ed7ce8ad8240374ce007092adf3b71fcc8bfb778` |
| `gg_discriminant_groups_20261217.png` | `studies/calo_designs/figures/gg_discriminant_groups_20261217.png` | `431427823240935d3e6956fdaefdea54472aa7c144b01152a7b2cc2497fa9653` |
| `gg_calo_scan_20261217.png` | `studies/calo_designs/figures/gg_calo_scan_20261217.png` | `b2df972cfa72584958d3ceda12ceced24debb56b4ba984e757ff49f352fe8a95` |
| `gg_toy_sm_fit_20261212.png` | `studies/calo_designs/figures/gg_toy_sm_fit_20261212.png` | `2c9387f26c1d3b6603a620402aaa676612ce1beb65ab66a3638a86bc707e025a` |
| `gg_toy_limit_fit_20261212.png` | `studies/calo_designs/figures/gg_toy_limit_fit_20261212.png` | `2e1d0d0765b1d98cdbfb0cf111a9aacd865fdb4521ee34dda3f3ae3c6ecf96a1` |
| `gg_toy_ensemble_20261212.png` | `studies/calo_designs/figures/gg_toy_ensemble_20261212.png` | `2210d0ddf282e1390a45eb76d79a98650a506468953fa5279433d1333a7e953c` |
| `gg_feas_veto_factors.png` | `studies/calo_designs/figures/gg_feas_veto_factors.png` | `58c58b006885f2250d86ead0e5847b216ac9e97e63ad9f9f2600df8815efffaa` |
| `gg_expected_datasets_20261218.png` | `studies/calo_designs/figures/gg_expected_datasets_20261218.png` | `02faa27bc8ea632cd165df0251a61b2fa4e1d56573e74e3948a10b2268097bfe` |
| `gg_bdt_efficiency_curves_20261218.png` | `studies/calo_designs/figures/gg_bdt_efficiency_curves_20261218.png` | `79a4032832fe0b4d62d73a935949368ccf84c2648058920a7c36f9132044629e` |
| `gg_zbb_postbdt_truth_20261218.png` | `studies/calo_designs/figures/gg_zbb_postbdt_truth_20261218.png` | `e20c056a8ee686a260d87374558d1dbf9837ceb1458afbc1f4547cc68d932604` |
| `gg_zbb_postbdt_mass_20261218.png` | `studies/calo_designs/figures/gg_zbb_postbdt_mass_20261218.png` | `db15e22bab09b1b2962f1ff0af993c7f8c51e7f0d5e37417ccc1567ce9c13e12` |
| `gg_isolation_cone_20261218.png` | `studies/calo_designs/figures/gg_isolation_cone_20261218.png` | `348e1b6cab3ad64bd3711f999e09d79ea47b1060c36347b14ac4cdc481a22e30` |
| `gg_zbb_filtered_campaign_20261218.png` | `studies/calo_designs/figures/gg_zbb_filtered_campaign_20261218.png` | `7267413801c1ea983d50a5a02ff7c7c40f2595485edadc9c7d7e5c9f04225780` |

## Numerical inputs and reproduction

- Discriminant review:
  `docs/data/gg_discriminant_review_20261217.json`
  (`bdc4a17e06be3e64c9e6465f7a9691b68b221287d89ba8a303b2927dc8a34338`),
  generated by
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_discriminant_review.py`.
- Calorimeter scan:
  `docs/data/gg_calo_scan_20261217.json`
  (`feb7beaad1eebc28a5dd7da79c306b7ca4f15c119f84b59d63ca1042cf15e5b4`),
  generated by
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_calo_scan_summary.py`,
  from `config/calo_designs_scan_gg_20261217.json`.
- Toy validation:
  `docs/data/gg_toy_fit_20261212.json`, generated from the historical Zbb-only
  `best` templates.
- $B^0\to\pi^0\pi^0$ veto and stress tests:
  `docs/data/gg_pi0_veto_designs_angular_20261206.json`, together with the
  fixed-yield inputs in `docs/data/gg_sm_reach_20261212.json`.
  The reproducible stress output is
  `docs/data/gg_pi0pi0_rejection_20261218.json`, generated by
  `studies/calo_designs/gg_pi0pi0_rejection.py`; it reproduces the frozen
  reach baseline with zero maximum deviation and records the forced
  $B^0\to\pi^0\pi^0$ merged/resolved/vetoable pair response.
- All-truth container-emulation closure update (2026-12-18):
  `docs/data/calo_container_multi_design_20261218.json`,
  `docs/data/calo_container_closure_{bs2gg,bd2gg,zbb,upstream,alfa}_20261218.json`;
  `truth_pool="all"` is the default, with `truth_pool="linked"` retained for
  reproducing the 2026-12-17 closure.
- Geometry and response parameters:
  `config/calo_designs_v3.json`, `config/calo_designs_card_closure.json`,
  `docs/CALO_CONTAINER_EMULATION_2026-12-17.md`.
- Frozen 2026-12-12 reach inputs remain as in the prior snapshot; see
  `presentations/b0_gammagamma_flavour_20261212/README.md`.
- Post-BDT diagnostics (2026-12-18):
  `docs/data/gg_postbdt_diagnostics_20261218.json`,
  generated by `myenv/bin/python studies/calo_designs/gg_postbdt_diagnostics.py`;
  truth-link audit `docs/data/gg_zbb_truth_links_tight_20261218.json`.
  The 100k truth-filter pilot retained 9 events ($9\times10^{-5}$); the lxplus validation retained 7 events ($7\times10^{-5}$); the
  filtered campaign is a truth-prefiltered shape/statistics sample, not a
  replacement for the central inclusive Zbb normalisation. Full campaign
  submitted as lxhtc cluster 10006805 (220 jobs); validation chunk
  000900001 completed with 7 retained, 5 candidates and 0 above BDT 0.999.

Build:

```bash
bash presentations/b0_gammagamma_flavour_20261218/build.sh
```

## Claim boundary

- The discriminant and scan samples are bounded subsets; the discriminant
  review is not a full-stat held-out retraining.
- The scan fixes angular response and pointing; it does not measure background
  rejection or a new Asimov sensitivity.
- The granularity-sensitive neutral response is the separate merged/resolved
  pi0/eta veto study, not the prompt-photon width.
- The frozen 2026-12-12 reach and four-flavour reference numbers are unchanged.
