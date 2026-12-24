# B⁰/B_s → γγ feasibility deck (2026-12-11)

## Purpose and result

Self-contained 22-frame Beamer review of the frozen B⁰/B_s → γγ feasibility
estimate: generation, observable candidate construction, truth labelling,
selection, calorimeter-dependent mass response and merged/resolved π⁰ topology,
physical normalisation, the Asimov fit, and the Z → bb/cc/ss/ud and
B⁰ → π⁰π⁰ backgrounds.

The answer is **expected Asimov discovery significance, not an observation**:
only the idealised `best` design crosses 5σ, with **Z(B⁰) = 5.892** in the named
`pi0_0p2_eta_1p0` veto scenario. IDEA crystal is nearest at **4.733**. Without
the veto no design reaches 5σ (`best`: 3.135). The 5σ line alone does not establish
experimental feasibility.

The named veto scenario is **not PI-endorsed**. Signal and Zbb efficiencies are
measured; Zcc/Zss/Zud are assumed equal to Zbb; factors are measured at BDT > 0.4
and factorised to the selected tighter cuts. The fixed B⁰ → π⁰π⁰ fit component is
not scaled by the veto.

## Files

- `b0_gammagamma_feasibility_20261211.tex`: deck source.
- `b0_gammagamma_feasibility_20261211.pdf`: compiled 22-page, 16:9 output.
  SHA-256: `65dd5a9380f9431673c37e48e079b42cfcfc07d317d62a16a073e723a438baee`.
- `build.sh`: reproducible two-pass `pdflatex` build.
- `figures/gg_feas_*.png`: five presentation figures.
- `figures/gg_b0_feasibility_summary.json`: selected values and veto scale factors.
- `figures/figure_sources.json`: SHA-256 of the three frozen physics inputs.
- `../../studies/calo_designs/gg_b0_feasibility.py`: presentation-only renderer.
- `../../docs/GG_B0_FEASIBILITY_REVIEW_2026-12-11.md`: PI review note.

## Reproduce the presentation only

From the repository root, with `myenv` available:

```bash
myenv/bin/python studies/calo_designs/gg_b0_feasibility.py
bash presentations/b0_gammagamma_feasibility_20261211/build.sh
```

The renderer reads the frozen JSONs below and writes the same figures to
`presentations/b0_gammagamma_feasibility_20261211/figures/` and
`studies/calo_designs/figures/`, plus the two JSON products in the deck's
`figures/` directory. The website build publishes the latter figure copies.

**Do not rerun** `config/studies/lbgamma_v5_production.yaml yields`,
`studies/calo_designs/gg_sm_reach.py`, generation, reconstruction, BDT training,
veto measurement, or any reach fit for this deck. The v1/v2/v3 assets under
`plots/calo/` and `plots/calov3/` remain frozen.

## Selection scope

The γγ BDT has **25 inputs**, including five associated-jet and five other-jet
Weaver scores. There is **no explicit b-jet requirement or rectangular b-tag
veto**: the scores are BDT inputs and the classifier was trained against Z → bb
candidates only. The measured Z → cc/ss/ud background is therefore not removed
by b tagging. An explicit `gg_ft_B_other` or `gg_ft_B_associated` requirement
would be a new named selection scenario requiring signal efficiency and
mistag rates measured on all four Z flavours.

## Frozen physics sources and SHA-256

| Source | SHA-256 |
|---|---|
| `docs/data/gg_sm_reach_20261210.json` | `446d937d3d7881959fe7f10391acf06eceb1928e7636925affe97d8d7a7645dd` |
| `presentations/calo_designs_v3_20261206/signal_designs_summary.json` | `2f265dc2502141649e7ce3f2703db86c57e57526a00c2f9869747444bea74413` |
| `docs/data/gg_pi0_veto_designs_angular_20261206.json` | `651d05eab41d186b656e84fcf5fd7261aab525575346821b2f0c19eb9bd820cc` |
| `config/radiative_bf_reference.json` | `93d9301901287138b41fee912e0aceedec07d5bf950efa0865b0d4a696e3a7de` |
| `studies/calo_designs/gg_sm_reach.py` | `4c2701a8142bdc9ac491947e582f8acb802632ab54bc708ad933c28c1cd16ca0` |
| `studies/calo_designs/gg_b0_feasibility.py` | `9d4584cfcff5add51ef490efff4fb56bca6b8e10a515f2fd7fefb518affff44b` |
| `config/studies/sig_v5_calo_v3_gg.yaml` | `b412ccbe169cec432f974367339968435a4860a87135b221bd201168379da3db` |
| `config/studies/zbb_v5_mva_gg.yaml` | `5fd2b017fd5e970eb63b00fdade792c678e5a714a36b656322a71caa2d90d7f0` |
| `config/studies/zbb_v5_bdt_gg.yaml` | `00d8aec8a0ab206731779fad6f6fa35e7cb8a25fbdec36c725f38bcbd866311e` |
| `config/studies/zqq_v5_gg.yaml` | `f52a82a037772774136fe23c34d38f99fb2e24ce8619012c0407c62fcc2629be` |
| `config/mode_bdt_features.json` | `9ead717b44e314133fc356e9976bf9247a9015ee44c29de78481ec042f6379c7` |
| `docs/data/mode_bdt_gg_20261205.json` | `cd79cf5052843ac5265cb508af4f9cfc6aedf0c3d1a211b39a3498343cc8b7de` |

The first three are the renderer's direct inputs. `figure_sources.json` stores
the same three hashes so the deck can detect a changed frozen source.

Figure hashes:

| Figure | SHA-256 |
|---|---|
| `gg_feas_component_yields.png` | `ebd30c95ac3c8ad1b8fb6e6255259c1caf8f783e573481037567fa65b20d7674` |
| `gg_feas_mass_and_fakes.png` | `2c4ce40ae4ea694e57c208a37872886b10499197aac197123eeb3388d80f978f` |
| `gg_feas_significance_scan.png` | `81e0bd044d894c71509016d4b57de3a5923c21bdec918c41f2646f16334616f8` |
| `gg_feas_veto_factors.png` | `58c58b006885f2250d86ead0e5847b216ac9e97e63ad9f9f2600df8815efffaa` |
| `gg_feas_zflavour.png` | `62cba86e727101760db06fb7ec4568e0fb2fa39f8c36ff1de7a3d54197302f97` |

## Frozen fit convention

The outer Asimov fit has **70 Poisson bins of 20 MeV over 4.6–6.0 GeV**. The
per-design B⁰/B_s DSCB signal templates are built with **internal 5 MeV fit bins
and a 1 MeV integration grid**. These are two different levels of binning and
must not be conflated.

Free normalisations: B⁰, B_s, total Z → qq̄. Fixed: B⁰ → π⁰π⁰ yield, using the
KDE shape and physical rate. Each measured Z flavour has a weighted exponential
with its actual-cut slope; the weighted flavour composition is retained while
the total Z normalisation floats. Expected Z = sqrt(2ΔNLL) from the profile
likelihood; Fisher matrix gives the yield precision; the B⁰ limit is the expected
95% CL bound with its yield set to zero.

## Sample accounting

- 100,000 generated decays per signal mode: B⁰ → γγ, B_s → γγ, B⁰ → π⁰π⁰.
  Both π⁰ → γγ are forced for the π⁰π⁰ sample. Forced counts are not an
  inclusive Z → bb yield.
- Frozen Parquet: 1,330,816 rows; 90,849 B⁰ → γγ, 90,276 B_s → γγ,
  33,476 π⁰π⁰, 211,231 Zbb, 226,349 Zcc, 303,342 Zss, 508,221 Zud.
- Candidate construction uses only observable photons. Truth labels and
  ancestry are attached afterwards; truth is not an input selection.
- Distinct candidate rows, candidate-bearing events, truth-matched candidates,
  generated decays, and physical expected yields are different denominators.
- Zbb: 43,959,184 slice events (test split, weight ×4) plus 394,779,453 soft
  events (weight ×1); 405,769,249 effective events; 2,218.009379 per candidate.
  Raw input total: 438,738,637.
- Zcc/Zss/Zud: 49,963,005 / 49,863,503 / 49,824,226 input events;
  weights 14,446.689 / 18,771.244 / 32,755.150 per candidate.
- Physical normalisation: N_Z = 6×10¹²; B(Z → bb/cc/ss/ud) =
  0.15/0.1203/0.156/0.272; f_d = 0.4, f_s = 0.1 (repository conventions);
  N(B⁰) = 7.2×10¹¹, N(B_s) = 1.8×10¹¹.
- B(B⁰ → γγ) = 1.352×10⁻⁸, B(B_s → γγ) = 2.964×10⁻⁷,
  B(B⁰ → π⁰π⁰) = 1.46×10⁻⁶, B(π⁰ → γγ) = 0.98823;
  effective π⁰π⁰ product = 1.425833858034×10⁻⁶.
- v3 fake summary source is `sig_v5_calo_v3_gg`, 100,000 generated decays.
  The older v1 1k values are historical and are not the current result.

## Working-point numbers to preserve

| design | BDT cut | DSCB σ (MeV) | Z(B⁰), no veto | Z(B⁰), veto |
|---|---:|---:|---:|---:|
| nominal | 0.9999 | 139.11 | 0.553 | 0.983 |
| IDEA towers | 0.9999 | 139.11 | 0.556 | 0.989 |
| IDEA crystal | 0.99995 | 36.05 | 2.527 | 4.733 |
| CLD | 0.99995 | 149.37 | 0.518 | 1.009 |
| ALLEGRO | 0.99995 | 77.35 | 1.233 | 2.347 |
| GRAiNITA | 0.9999 | 59.03 | 1.687 | 3.228 |
| best | 0.9999 | 25.02 | 3.135 | 5.892 |

Best-design vetoed B⁰ upper limit: 4.4892630065×10⁻⁹. B_s significance:
16.823 without veto, 31.600 with veto.

At BDT > 0.9999, raw Zbb/Zcc/Zss/Zud = 199/86/87/771; expected = 0.475/1.242/
1.633/25.254 million. At BDT > 0.99995, raw = 104/33/39/351; expected =
0.237/0.477/0.732/11.497 million. Z → ud dominates.

Nominal expected yields before → after veto: B⁰ 4,410.95 → 3,885.97; B_s
23,991.86 → 21,691.68; Z 28.604M → 6.974M; π⁰π⁰ 21,702.33 unchanged.
Best: B⁰ 4,410.75 → 4,327.29; B_s 23,994.53 → 23,640.69; Z 28.604M → 7.763M;
π⁰π⁰ 8,705.57 unchanged.

## Limitations and PI decision

- Tight-cut background MC statistics are small; 0.99998 is MC-limited and is
  not a working point. Per-flavour exponential slopes carry unquantified
  MC-shape uncertainty even though all quoted profile fits converged.
- `pi0_0p2_eta_1p0` is a named, unendorsed scenario. Light-flavour veto
  efficiencies and factorisation from BDT > 0.4 to the selected cuts are
  assumptions.
- BDT inputs and fake-Z mass shapes are nominal Delphes for every design.
  Signal efficiency uses the BDT-training production, not an independent sample.
- No systematics, fit-model uncertainty, data-driven background normalisation,
  photon-misID scenario, or exhaustive non-Z/physics-cocktail decomposition.
- A 5σ Asimov benchmark is not by itself a measurement proposal.

PI decision requested: endorse the named veto scenario and the
0.9999/0.99995 working-point family, or require direct light-flavour veto
measurement and larger tight-cut background production. A larger Zbb
cluster-prototype campaign requires a defined builder, resource estimate and
acceptance criteria first.

## Website

`tools/radiative_site/build_site.py` publishes the five figures under
`plots/gg/`, this PDF under `slides/`, the full method/result block at
`bgammagamma.html#feasibility`, and a status entry. Frozen v1/v2/v3 sections
remain labelled historical and unchanged.
