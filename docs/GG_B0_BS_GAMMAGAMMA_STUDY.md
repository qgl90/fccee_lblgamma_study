# B⁰/Bₛ → γγ at FCC-ee: frozen baseline and extension programme

> **Published step-by-step summary:** the single-page overview
> `b2gg_study.html` in the study website collects the frozen answer, the
> E3/E5 stress tests, BG-1, the explicit b-tag scenario and the BF-ratio
> projection. This document remains the detailed study note and extension
> programme.

## 1. Purpose and status

This is the entry point for the B⁰ → γγ and Bₛ → γγ Tera-Z sensitivity study:
what the **frozen 2026-12-12 all-flavour reference** computes, which inputs are
measured or assumed, how to reproduce it, and what must be added before a
measurement proposal. It supersedes neither the analysis contracts in
`docs/ANALYSIS_WORKFLOW.md` nor the detailed review notes.

**Current frozen reference (2026-12-12).** The reference detector is
`cards/card_IDEA.tcl`; all other detectors are named scenarios. The selection is
the all-flavour BDT, trained on Zbb/cc/ss/ud with equal total weight per flavour
and using five candidate-jet and five other-jet flavour scores. For each design the
reference cut minimizes the expected σ(ln(Bₛ/B⁰)) among cuts with Z(B⁰) ≥ 5;
if no cut reaches that regime, the maximum-significance cut is used and the B⁰
result is a limit. The measured Z background, the detector response and the
named `pi0_0p2_eta_1p0` veto are included. The 2026-12-10 Zbb-only checkpoint
`5514a8cc379a89ed08948d61ff2c05d120ef083c` and its 22-frame deck are retained
as **frozen history**, not as the current selection.

The physics result is an **expected Asimov discovery significance**, not an
observation. With the named veto every design reaches at least 5σ for B⁰;
nominal gives 6.199 and CLD 5.563. At the same cuts without the veto, nominal
IDEA, IDEA towers and CLD are below 5σ (3.960, 3.986 and 3.321). The four other
main designs remain above 5σ. The veto is **not PI-endorsed**. (Update 2026-12-24: with the
corrected Z→bb̄ weight and without the light-flavour training events, nominal is
6.41 and CLD 5.65, `docs/data/gg_sm_reach_20261224.json`; see
`docs/CODE_REVIEW_FIXES_2026-12-24.md`.) The 2026-12-12 reach is
not a held-out validation: it reuses Zcc/Zss/Zud BDT training events and
has no MC-shape, detector or complete feed-down uncertainty model.

### Authoritative frozen products

| Product | Role |
|---|---|
| `docs/data/gg_sm_reach_20261212.json` | **Current frozen** all-flavour precision reference, all designs and BDT points |
| `docs/data/gg_flavour_bdt_20261212.json` | All-flavour model training, test AUC and per-flavour efficiencies |
| `docs/data/gg_flavour_reach_20261212.json` | All-flavour cut scan (working input to the frozen selection) |
| `docs/data/gg_flavour_ratio_20261212.json` | Frozen BF-ratio and λ-ratio projection |
| `docs/data/gg_sm_reach_20261210.json` | Historical Zbb-only frozen reach; retained for closure and provenance |
| `docs/data/gg_sm_reach_comparison_20261210.json` | Frozen comparison summary |
| `docs/data/gg_sm_reach_zbb_only_20261210.json` | Obsolete Zbb-only comparison, retained for provenance |
| `docs/GG_SM_REACH_REVIEW_2026-12-10.md` | Fit method, counts, caveats and PI decisions |
| `docs/GG_B0_FEASIBILITY_REVIEW_2026-12-11.md` | Full-background presentation review |
| `presentations/b0_gammagamma_feasibility_20261211/` | Deck, five figures and source hashes |
| `studies/calo_designs/gg_sm_reach.py` | Frozen collection and Asimov-fit implementation |
| `studies/calo_designs/gg_b0_feasibility.py` | Presentation-only reader/renderer; no refit |
| `docs/data/gg_test_split_validation_20261211.json` | E4 test-only signal validation; frozen background and fit held fixed |
| `docs/data/gg_feeddown_pilot_20261211.json` | E2 mass-only feed-down acceptance and normalization checkpoint |
| `docs/data/gg_normalization_scenarios_20261211.json` | Proposed E1 production/mixing scenarios; not frozen |
| `docs/data/gg_regenerated_closure_20261211.json` | E3 historical same-event Bₛ detector comparison |
| `docs/data/gg_detector_response_20261212.json` | E3 analytic response, truth closure and named-systematic checkpoint |
| `docs/data/gg_simultaneous_fit_20261212.json` | E5 simultaneous B⁰/Bₛ likelihood with nuisances and toys |
| `docs/data/gg_explicit_btag_pilot_20261211.json` | Historical 995-row explicit opposite-jet b-tag spot check |
| `docs/data/gg_background_decomposition_20261212.json` | BG-1 exact truth decomposition of all inclusive Z→qq̄ candidates; closes to the frozen Z yield |
| `docs/data/gg_flavour_tag_background_20261212.json` | Full Stage-1 `gg_ft_B_other` efficiency by Z flavour, signal and π⁰π⁰ |
| `docs/data/gg_btag_reach_20261212.json` | Named b-tag yield-scaled projection; frozen templates, no new fit |
| `docs/data/gg_toy_fit_20261212.json` | Profile-likelihood Poisson toy fits, significance and 95% CL limits; frozen `best` templates |
| `studies/calo_designs/gg_toy_fit.py` | Toy pseudo-experiment generator and fitter |

The deck README records SHA-256 hashes. In particular, the frozen fit JSON has
`446d937d3d7881959fe7f10391acf06eceb1928e7636925affe97d8d7a7645dd` and the
22-page PDF has
`65dd5a9380f9431673c37e48e079b42cfcfc07d317d62a16a073e723a438baee`.

*Staged Stage-1 v6 checkpoint (2026-12-18):* the clean container-emulated
processing, frozen six-design table, proposed rectangular preselection,
bounded efficiency/rejection scan and 1k validation are in
`docs/GG_STAGE1_PRESELECTION_REVIEW_2026-12-18.md`. This checkpoint precedes
the production rerun and BDT retraining; it does not replace the frozen
2026-12-12 reach products.

## 2. Physics target and normalisation

### 2.1 Branching fractions and theory precision

The frozen inputs in `config/radiative_bf_reference.json` are the CP-averaged
SM predictions of Y.-L. Shen, Y.-M. Wang and Y.-B. Wei, JHEP 12
(2020) 169, [arXiv:2009.02723](https://arxiv.org/abs/2009.02723),
Eq. (159):

| Quantity | Frozen central value | Theory uncertainty | Relative theory uncertainty |
|---|---|---|---|
| \(\mathcal B(B^0\to\gamma\gamma)\) | \(1.352\times10^{-8}\) | \(+1.242/-0.745\times10^{-8}\) | \(+92\%/-55\%\) |
| \(\mathcal B(B_s\to\gamma\gamma)\) | \(2.964\times10^{-7}\) | \(+1.800/-1.614\times10^{-7}\) | \(+61\%/-54\%\) |

These are **time-integrated CP-averaged values for flavour-tagged coherent
\(B\bar B\) production**, not production-time rates and not untagged
time-integrated values. The frozen central values remain the Asimov inputs.
They are not precision targets by themselves; replacing only a central number
would silently change every yield and significance. arXiv:2207.02691 studies
long-distance corrections but provides no replacement CP-averaged numerical
BFs, so the frozen values are not relabelled as a 2022 update.

The experimental context is unchanged: Belle + Belle II reported
\(3.7^{+2.2}_{-1.8}\pm0.5\times10^{-8}\) for B⁰ → γγ (2.5σ) and a 90% CL limit
\(6.4\times10^{-8}\); the Bₛ limit is \(3.1\times10^{-6}\). The question is whether
an FCC-ee measurement can test the SM value and its large theory uncertainty.

### 2.2 Frozen production conventions and sourced E1 scenario

The frozen conventions are

\[
N_Z=6\times10^{12},\quad
\mathcal B(Z\to bb/cc/ss/ud)=0.15/0.1203/0.156/0.272,
\]
\[
N(B^0)=N_Z\,\mathcal B(Z\to bb)\,2f_d=7.2\times10^{11},\qquad
N(B_s)=N_Z\,\mathcal B(Z\to bb)\,2f_s=1.8\times10^{11},
\]

with \(f_d=0.4\) and \(f_s=0.1\). These are repository conventions retained for
closure. The Z → ud value combines uūbar and dd̄bar under an equal-down-type
assumption; Z → ss is a 15.6% down-type average, not a strange-only measurement.

`config/gg_b0_bs_theory_20261211.json` is the E1 versioned input, status
`proposed_not_frozen`. It records PDG 2026
\(\mathcal B(Z\to bb)=0.1512\pm0.0005\) and
\(\mathcal B(Z\to cc)=0.1203\pm0.0021\), the HFLAV Z-decay averages
\(f_d=0.408\pm0.007\) and \(f_s=0.100\pm0.008\), and the PDG up-type
\(0.116\pm0.006\) and down-type \(0.156\pm0.004\) averages. HFLAV 2026 states
that no newer Z-decay fragmentation average is available; the fragmentation
table is therefore the HFLAV 2020 one.

The sourced production scenario gives \(N(B^0)=7.402752\times10^{11}\) and
\(N(B_s)=1.8144\times10^{11}\), compared with the frozen
\(7.2\times10^{11}\) and \(1.8\times10^{11}\). The HFLAV correlations
\(\rho(f_d,f_s)=-0.633\), \(\rho(f_d,f_{\rm baryon})=-0.813\) and
\(\rho(f_s,f_{\rm baryon})=0.064\) are recorded, with
\(f_{\rm baryon}=0.084\pm0.011\). E1 closure is exact for the frozen
\(N(B^0)\), \(N(B_s)\) and tagged reference BFs. The sourced production
scenario is a new named scenario, not a frozen-yield update.

Dedicated \(Z\to ss\) and \(Z\to ud\) measurements are not invented.
Correlations among the Z flavour fractions remain an open E2/E5 input; the
up/down-type assignments retain the repository equal-flavour convention.

### 2.3 Tagged, untagged and production-time rates

The frozen fit uses one time-integrated Bₛ yield and no decay-time-dependent
acceptance. It must **not** be multiplied by another full mixing correction.
E1 separates the conventions.

Define \(x=\Gamma t\), \(y=\Delta\Gamma/(2\Gamma)\) and
\(\Delta\Gamma=\Gamma_L-\Gamma_H\). For CP-averaged untagged decays,

\[
\frac{dN}{dx}\propto e^{-x}
\left[\cosh(yx)+A_{\Delta\Gamma}\sinh(yx)\right],
\]

with the **plus sign** of the Dettori–Guadagnoli convention
([arXiv:1804.03591v3](https://arxiv.org/abs/1804.03591v3), Eq. (2)). The
three full-acceptance rates are

\[
\mathcal B_{\rm th}\quad(\text{production time}),\qquad
\mathcal B_{\rm tag}=\frac{\mathcal B_{\rm th}}{1-y^2},\qquad
\mathcal B_{\rm untagged}=\mathcal B_{\rm th}
\frac{1+A_{\Delta\Gamma}y}{1-y^2}.
\]

For equal B/B̄ in the SCET coherent **flavour-tagged** setup, the sinh term
integrates to zero. The SCET table used reference \(y_d=0.0023\) and
\(y_s=0.0645\), hence
\(\mathcal B_{\rm th}=\mathcal B_{\rm tag}(1-y_{\rm ref}^2)\). Current
HFLAV/PDG 2026 inputs are

\[
\Gamma_s=0.6600\pm0.0024\ {\rm ps}^{-1},\quad
\Delta\Gamma_s=+0.0783\pm0.0035\ {\rm ps}^{-1},\quad
\rho(\Gamma_s,\Delta\Gamma_s)=-0.09,
\]

giving \(y_s=0.05931818\pm0.00267955\). For B⁰ the HFLAV constraint
\(\Delta\Gamma_d/\Gamma_d=0.005\pm0.010\) gives \(y_d=0.0025\pm0.005\).
The polarization-weighted mass-eigenstate asymmetries are

\[
A_{\Delta\Gamma}(B^0)=0.19374,\qquad
A_{\Delta\Gamma}(B_s)=0.2779014993.
\]

The latter uses SCET Table 3 values
\(A_\parallel=-0.9999507\), \(A_\perp=+0.9998180\) with
\(f_\parallel=0.361\), \(f_\perp=0.639\); the perpendicular value is close to
\(+1\), not \(-1\). Helicity-resolved values must not be collapsed to one
\(A_{\Delta\Gamma}=\pm1\) nuisance.

E1 conversion factors relative to the frozen tagged reference are:

| Meson | Production time | Tagged, current \(y\) | Untagged, current \(y\) |
|---|---|---|---|
| B⁰ | 0.99999471 | 1.00000096 | 1.00048531 |
| Bₛ | 0.99583975 | 0.99935613 | 1.01583013 |

The untagged Bₛ scenario is therefore about 1.6% above the frozen tagged value;
the production-time scenario is about 0.42% below. These are named theory
scenarios, not new frozen reach numbers. The nominal FCC-ee γγ measurement is
untagged, while the frozen baseline remains the tagged-theory reference; PI
endorsement of the experimental convention is pending.

For a proper-time acceptance \(\epsilon(x)\), the observed rate is

\[
\mathcal B_{\rm obs}=\mathcal B_{\rm th}\int_0^\infty
\epsilon(x)e^{-x}[\cosh(yx)+A_{\Delta\Gamma}\sinh(yx)]\,dx .
\]

E1 implements constant, step and exponential acceptances, Gauss–Laguerre
quadrature for smooth acceptances, and first-order \(y\) propagation including
the \(\Gamma_s\)–\(\Delta\Gamma_s\) correlation. A constant factor cannot
describe a time-dependent acceptance. Since γγ has no decay vertex, the nominal
analysis has no per-event decay-time observable; an acceptance-weighted integral
is a scenario only if the simulation supports it.

Reproduce the E1 table with:

```bash
myenv/bin/python studies/calo_designs/gg_normalization.py \
  --config config/gg_b0_bs_theory_20261211.json \
  --out docs/data/gg_normalization_scenarios_20261211.json
myenv/bin/python -m pytest -q studies/calo_designs/test_gg_normalization.py
```

Observed test result: **19 passed in 0.90 s**. The generated scenario JSON
reproduces the frozen closure values exactly.

**E1 checkpoint and PI review note.** The versioned inputs, normalisation
module, closure tests and named scenarios are implemented, with 19 passing
tests. Status remains `proposed_not_frozen`: the sourced production scenario
changes \(N(B^0)\) from \(7.2\times10^{11}\) to \(7.402752\times10^{11}\)
and \(N(B_s)\) from \(1.8\times10^{11}\) to \(1.8144\times10^{11}\).
The FCC-ee untagged Bₛ convention would be 1.01583013 times the frozen tagged
reference. PI decisions are required on sourced versus frozen production,
tagged versus untagged time integration, and whether a decay-time-dependent
acceptance is physically measurable for γγ. The frozen 2026-12-10 baseline
remains unchanged and the scenarios must not be silently substituted into E5.

### 2.4 E2 feed-down branching-fraction inventory

The E2 pilot is a mass-acceptance checkpoint, not a complete physical
background model. It measures all six forced neutral feed-down modes with one
consistent denominator. Branching inputs remain distinct:

| Forced mode | B → f input | π⁰/η → γγ chain | Status |
|---|---:|---:|---|
| B⁰ → π⁰π⁰ | \((1.46\pm0.19)\times10^{-6}\) | \(0.98823^2\) | measurement |
| B⁰ → π⁰η | \((4.1\pm1.7)\times10^{-7}\) | \(0.98823\times0.3936\) | measurement |
| B⁰ → ηη | \(1.0\times10^{-6}\) | \(0.3936^2\) | 90% CL upper limit |
| Bₛ → π⁰π⁰ | \(7.7\times10^{-6}\) | \(0.98823^2\) | 90% CL upper limit |
| Bₛ → π⁰η | \(1.0\times10^{-3}\) | \(0.98823\times0.3936\) | 90% CL upper limit |
| Bₛ → ηη | \(1.43\times10^{-4}\) | \(0.3936^2\) | 90% CL upper limit |

The forced EvtGen decays already contain π⁰/η → γγ. Their effective products
are therefore \(B(B\to f)\,B(\pi^0\to\gamma\gamma)^{n_{\pi^0}}
B(\eta\to\gamma\gamma)^{n_\eta}\); a forced branching fraction must not be
used in place of the measured/limit B → f input. An upper-limit mode produces
only an upper-limit yield, not a central peaking-background estimate.

## 3. Frozen reconstruction and selection

The chain is v5 built on the v3 reconstruction scenario, with 100k generated
events per forced mode. Candidates are built from observable Delphes photons
first; truth identity and ancestry are attached afterwards. Truth is not an
input to the observable selection. The pair rule is sign-invariant and both
self-conjugate final states are included. The original-thrust hemisphere is
used; there is no π⁰/η mass, opening-angle, merged-cluster or explicit b-tag
requirement.

The γγ BDT has **25 inputs**, not 26: photon kinematics, event-shape/balance and
isolation variables, plus five associated-jet and five other-jet Weaver flavour
scores. The other jet is normally in the opposite hemisphere. These scores are
classifier inputs, not a rectangular tag. Training uses truth-matched γγ signal
against **Z → bb candidates only**. Consequently Z → cc, ss and ud remain in the
measured background and are not suppressed by an independently measured b-tag
efficiency. At BDT > 0.9999 in the stored samples, Z → ud actually survives
less often than Zbb (0.152% versus 0.254%), but its expected yield is still
53× larger because its per-candidate weight is 14.8× larger and the Z → ud
production is larger. This is a normalisation statement, not evidence for
all-flavour training in the frozen model. A separate 2026-12-12 all-flavour
retraining now exists as a named scenario (§6.5) and is used for the updated
BF-ratio projection; the frozen Zbb-only baseline is unchanged. The measured
explicit `gg_ft_B_other > 0.5` scenario also suppresses Z → ud below Zbb (§5.2.1).

Candidate mass is excluded from the BDT, as are the photon-energy/opening-angle
combinations that would rebuild it. The selected per-design BDT working points
are 0.9999 for nominal/IDEA towers/GRAiNITA/`best`, and 0.99995 for
IDEA crystal/CLD/ALLEGRO. Selection uses the B⁰ Asimov significance **with**
the veto scenario, on the same frozen candidates for every design.

### Sample accounting and denominators

| Sample | Frozen accounting |
|---|---|
| B⁰ → γγ, Bₛ → γγ, B⁰ → π⁰π⁰ | 100,000 generated decays per forced mode |
| Frozen candidate table | 1,330,816 rows: 90,849 B⁰, 90,276 Bₛ, 33,476 π⁰π⁰, 211,231 Zbb, 226,349 Zcc, 303,342 Zss, 508,221 Zud |
| Signal efficiency | Distinct `(file,event_entry)` after BDT and fit-range requirement divided by 100,000 generated decays |
| Zbb input | 43,959,184 slice events (test split, weight ×4) + 394,779,453 soft events (weight ×1); 438,738,637 raw total |
| Zbb effective weight | \(394,779,453+0.25(43,959,184)=405,769,249\) effective events; 2,218.009379 per candidate |
| Zcc/Zss/Zud input | 49,963,005 / 49,863,503 / 49,824,226 events; weights 14,446.689 / 18,771.244 / 32,755.150 |
| π⁰π⁰ diagnostic | Forced decays with a candidate in the stated window; not an inclusive Z → bb yield |

Rows, candidate-bearing events, truth-matched candidates, generated decays and
physical expected yields are different denominators. The forced B⁰ → π⁰π⁰
sample has both π⁰ → γγ decays and is not a Z → bb production estimate.

## 4. Calorimeter scenarios and predicted signal lineshapes

The per-design signal response is a truth-level ECAL emulation on the common
Delphes IDEA production, not a regenerated detector sample. The B⁰/Bₛ
lineshape is a double-sided Crystal Ball (DSCB): a Gaussian core with power-law
low- and high-mass tails. The fitted parameters are the peak \(\mu\), width
\(\sigma\), left/right tail transitions and tail powers. The JSON records the
width, peak and fit count at the selected point; the fitter constructs the full
template and its tails.

| Design | BDT cut | B⁰ \(\epsilon\) | B⁰ \(\mu\) [GeV] | B⁰ \(\sigma\) [MeV] | Bₛ \(\epsilon\) | Bₛ \(\mu\) [GeV] | Bₛ \(\sigma\) [MeV] |
|---|---:|---:|---:|---:|---:|---:|---:|
| nominal IDEA | 0.9999 | 0.45313 | 5.2808 | 139.11 | 0.44969 | 5.3675 | 141.00 |
| IDEA towers | 0.9999 | 0.45305 | 5.2826 | 139.11 | 0.44969 | 5.3700 | 142.12 |
| IDEA crystal | 0.99995 | 0.30192 | 5.2797 | 36.05 | 0.29875 | 5.3663 | 36.18 |
| CLD | 0.99995 | 0.30181 | 5.2766 | 149.37 | 0.29867 | 5.3645 | 151.12 |
| ALLEGRO | 0.99995 | 0.30193 | 5.2785 | 77.35 | 0.29874 | 5.3661 | 78.24 |
| GRAiNITA | 0.9999 | 0.45310 | 5.2790 | 59.03 | 0.44973 | 5.3660 | 59.48 |
| idealised `best` | 0.9999 | 0.45311 | 5.2793 | 25.02 | 0.44974 | 5.3668 | 25.39 |

Here \(\epsilon\) is the selected, truth-matched efficiency per generated decay
inside the 4.6–6.0 GeV fit range, not a trigger or total reconstruction
efficiency. The twin peaks are separated by about 87 MeV. Crystal/best resolve
them and resolve more π⁰ → γγ fake partners; CLD's broad stochastic response
keeps it near 1σ despite fine pixels. The nominal/towers equality is expected:
the reference-card tower closure is the nominal response.

### E3 detector-response closure and resolution budget

**Status 2026-12-12 (pilot, not frozen):** `gg_detector_response.py` implements
the analytic propagation and a same-chunk truth closure. The input is one v3
B⁰ Stage-1 chunk on the Delphes IDEA production: 1,000 generated records, 872
event entries with candidates, 954 candidate rows and 848 truth-matched rows.
The `input_entry` identity check passed with zero mismatches in 7,632 photon
four-vector components and 32,729 reco-to-MC associations. The output is
`docs/data/gg_detector_response_20261212.json`; the figure is
`studies/calo_designs/figures/gg_detector_response_20261212.png`.

For \(m_{\gamma\gamma}^2=2E_1E_2(1-\cos\psi)\), the implementation uses

\[
\sigma_m^2 = E_1E_2\left[\sin^2(\psi/2)(r_1^2+r_2^2)
+ \cos^2(\psi/2)(s_1^2+s_2^2)\right],
\qquad
r_i^2=\frac{a^2}{E_i}+b^2+\frac{n^2}{E_i^2},
\]

with one Gaussian direction variance \(s_i^2\) per tangent component. The
\(\psi\to0\) and \(\psi\to\pi\) limits are exact; the parallel case has a finite
absolute width but an infinite relative width and is flagged outside the
linear regime. The predicted width uses truth photon kinematics; the observed
width is the emulated mass minus the truth pair mass. A 200-replica
event-cluster bootstrap carries the statistical error.

| Design | Predicted \(\sigma_{68}\) [MeV] | Observed \(\sigma_{68}\) [MeV] | Obs/pred | Energy variance | Angle variance |
|---|---:|---:|---:|---:|---:|
| IDEA towers | 125.3 | 127.8 | 1.020 | 0.081 | 0.919 |
| IDEA crystal | 38.4 | 37.2 | 0.968 | 0.985 | 0.015 |
| CLD | 165.6 | 161.9 | 0.978 | 0.994 | 0.006 |
| CLD, 0.8 mrad | 165.5 | 150.5 | 0.909 | 0.999 | 0.001 |
| CLD, 4 mrad | 167.3 | 163.5 | 0.977 | 0.979 | 0.021 |
| ALLEGRO | 85.5 | 81.8 | 0.957 | 0.978 | 0.022 |
| ALLEGRO, 0.8 mrad | 84.5 | 80.2 | 0.949 | 0.997 | 0.003 |
| ALLEGRO, 4 mrad | 88.6 | 88.5 | 0.999 | 0.924 | 0.076 |
| GRAiNITA | 59.5 | 58.0 | 0.974 | 0.991 | 0.009 |
| idealised `best` | 25.7 | 24.8 | 0.966 | 0.961 | 0.039 |

The range is 0.91–1.02; the pulls have RMS 0.95–1.03. The single 2.5σ
downward fluctuation is the CLD 0.8 mrad variant, whose angular term is
negligible; no width rescaling or tuning was applied. The physical conclusion
is robust: CLD is energy-dominated, IDEA crystal and `best` are also
energy-dominated, while the reference IDEA tower closure is angle-dominated.
For CLD, changing the angular resolution from 4 to 0.8 mrad changes the
predicted width by less than 1%; for ALLEGRO the corresponding change is
about 5%.

The nominal Delphes photon-energy response is linear over this sample:
response slope \((0.23\pm0.93)\times10^{-3}\) per \(e\)-fold, response at
10 GeV \((-0.07\pm0.87)\times10^{-3}\). A common 0.5% photon-energy scale
shifts the mass peak by 26.4 MeV for every design, while leaving the relative
width unchanged. That shift is about 1.0 predicted \(\sigma_{68}\) for `best`,
0.69 for IDEA crystal and 0.16 for CLD: absolute energy calibration matters as
much as the stochastic term for the narrow designs. Hypothetical response
rescaling gives, for example, \(\sigma_{68}\) from 165.6 to 328.6 MeV for CLD
with a doubled stochastic term, 38.4 to 68.7 MeV for IDEA crystal, and 25.7 to
38.5 MeV for `best`. Doubling the constant term gives 41.4 MeV for `best` but
only 169.0 MeV for CLD.

None of the DSCB tail fits is usable at this statistics: every fit is flagged
for a tail parameter at a bound and/or fewer than ten tail rows, so only the
Gaussian-core width is compared here. The sample is one chunk, the emulated
alternatives are truth-level responses on the same Delphes IDEA production,
and no merging, shower-shape, cluster-seed or threshold variant is measured.
The predictions are therefore not a replacement for a regenerated detector
sample. The separate historical Bₛ closure above is the only
emulation-versus-regenerated comparison.

**PI review note.** Question: does the analytic energy/angle budget explain the
design ordering, and is a common calibration error as important as resolution?
Assumption: one 1,000-event chunk, truth-level responses on the same Delphes
IDEA production, Gaussian-core width only. Comparison: predicted versus
observed \(\sigma_{68}\), plus named stochastic, constant, angular and 0.5%
scale stresses. Effect: all designs close within 0.91–1.02; CLD is
energy-dominated, IDEA crystal/`best` are energy-dominated, and the reference
IDEA tower is angle-dominated; a 0.5% scale shift is about one `best` core
width. Limitation: no usable tails, no regenerated alternative, no merging or
threshold model. Proposed next step: keep the frozen lineshapes and authorize
one regenerated alternative before treating these as detector systematics.

Reproduce:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python \
  studies/calo_designs/gg_detector_response.py \
  --reco-config config/b2gammagamma_reco_v5_mva_calo_v3.json \
  --out docs/data/gg_detector_response_20261212.json \
  --fig studies/calo_designs/figures/gg_detector_response_20261212.png
```

### Binning is a fit convention, not a detector prediction

Three numerical grids must not be conflated:

1. the physical DSCB lineshape and its non-Gaussian tails;
2. the **internal 5 MeV DSCB fit bins and 1 MeV integration grid** used to
   construct a unit-normalised signal template;
3. the **70 outer Poisson bins of 20 MeV over 4.6–6.0 GeV** used for the
   Asimov likelihood.

The 20 MeV outer bin width is not the mass resolution. The per-design widths in
the table come from the DSCB fit. The outer fit integrates each template over
the 20 MeV bins; changing the outer binning is a fit-model variation and must
be validated, not presented as a new detector scenario.

## 5. Background model and physical yields

### 5.1 Components in the frozen likelihood

The likelihood has four components:

| Component | Shape | Normalisation in the fit |
|---|---|---|
| B⁰ → γγ | Per-design DSCB | Free; Asimov central value at the SM prediction |
| Bₛ → γγ | Per-design DSCB | Free; Asimov central value at the SM prediction |
| Z → bb, cc, ss, ud | One weighted exponential per measured flavour, evaluated at the actual BDT cut | Relative flavour composition fixed by measured weighted candidates; total Z yield free |
| B⁰ → π⁰π⁰, both π⁰ → γγ | KDE of selected forced-sample candidates | **Fixed**, not floated and not scaled by the veto |

The π⁰π⁰ effective product is
\(1.46\times10^{-6}\times0.98823^2=1.425833858034\times10^{-6}\).
The exponential convention is \(\exp(-km)\), with the slope fitted separately
for each Z flavour at the actual cut. There is no flat-combinatorial substitute
for the measured light-flavour background.

Expected yields at the selected points are:

| Design | Scenario | B⁰ | Bₛ | Total Z | π⁰π⁰ |
|---|---|---:|---:|---:|---:|
| nominal | no veto | 4,410.95 | 23,991.86 | 28.604M | 21,702.33 |
| nominal | veto | 3,885.97 | 21,691.68 | 6.974M | 21,702.33 |
| `best` | no veto | 4,410.75 | 23,994.53 | 28.604M | 8,705.57 |
| `best` | veto | 4,327.29 | 23,640.69 | 7.763M | 8,705.57 |

For `best`, the measured scale factors are B⁰ 0.9811, Bₛ 0.9853 and Zbb
0.2714. Crystal keeps 0.9713/0.9783 of B⁰/Bₛ and 0.2665 of Zbb. The gain comes
from fake rejection, not from signal efficiency.

### 5.2 Tight-cut counts and the historical Z-flavour conclusion (2026-12-10)

| BDT cut | Raw Zbb/Zcc/Zss/Zud | Expected Zbb/Zcc/Zss/Zud |
|---|---|---|
| > 0.9999 | 199 / 86 / 87 / 771 | 0.475 / 1.242 / 1.633 / 25.254 million |
| > 0.99995 | 104 / 33 / 39 / 351 | 0.237 / 0.477 / 0.732 / 11.497 million |

Z → ud dominates. At 0.9999 the surviving fractions of produced Z events are
\(5.27\times10^{-7}\), \(1.72\times10^{-6}\), \(1.74\times10^{-6}\) and
\(1.55\times10^{-5}\) for bb/cc/ss/ud; the expected Zud/Zbb ratio is 53.2.
These small raw counts are also the main statistical weakness of the frozen
extrapolation. The 0.99998 tail is MC-limited and is not a working point.

**Explicit b-tag pilot, not the frozen selection.** The 771 Z→uū/dd̄
candidates at BDT > 0.9999 in 4.6–6.0 GeV are 771 distinct Stage 1 events
across 393 chunks. At BDT > 0.99995 there are 351 distinct events across 250
chunks. Spot-checking `zud/chunk_261.root` gives six exact cached score
matches at 0.9999. The frozen classifier uses both jet b scores but does not
require a minimum on either score; its background training sample is Z→bb.

For an offline check before the π⁰/η veto, read `gg_ft_B_other` from Stage 1
for every tight Zud survivor and deterministic spot samples from the other
flavours and signals. The table gives *events kept / events entering the tag*
at the `best` BDT and fit-mass point:

| Sample | Score > 0.1 | Score > 0.5 |
|---|---:|---:|
| B⁰ truth-matched | 61/64 | 58/64 |
| Bₛ truth-matched | 64/64 | 62/64 |
| Zbb | 32/32 | 30/32 |
| Zcc | 3/32 | 0/32 |
| Zss | 0/32 | 0/32 |
| Zud | 3/771 | 0/771 |

The 995 rows in the [pilot manifest](data/gg_explicit_btag_pilot_20261211.json)
were drawn from the frozen cache (`inputs.cands` in the frozen
JSON), requiring `score > 0.9999`; signals use `mass_best` and the truth
label for evaluation only, Z flavours use `mass_nominal`. The other samples
are sorted by `(file,event,score,mass_nominal)` and sampled without replacement
(`pandas.DataFrame.sample`, `random_state=20261211`). Each cache `event` is a
Stage 1 tree-row ordinal, not an EDM4hep entry; the join verifies the stored
mass and the BDT score where present. The opposite-jet cut itself uses no
truth. The associated-jet > 0.5 selection instead keeps only 1/64 of each
signal and 1/771 Zud.

Zero surviving Zud at 0.5 sets a one-sided 95% binomial upper bound of 0.39%
on *conditional* survival, not zero physical yield. The pilot was a spot check
with small samples; §5.2.1 replaces it with the full 1.1M-candidate tag
measurement. The tag and the π⁰/η veto are still not a joint independent
measurement, so the projection keeps the frozen normalization and is not a
replacement fit.

Reproduce with:

```bash
p=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies
c=$(jq -r '.inputs.cands' docs/data/gg_sm_reach_20261210.json)
myenv/bin/python studies/calo_designs/gg_explicit_btag_pilot.py \
  --cands "$c" --stage1-root "$p" --workers 20 \
  --out docs/data/gg_explicit_btag_pilot_20261211.json
```

#### 5.2.1 Full Stage-1 b-tag measurement (new named scenario)

The 995-row pilot above is superseded for the tag measurement by
`gg_flavour_tag_background.py`, which attaches `gg_ft_B_other` and
`gg_ft_B_associated` to **every** frozen inclusive candidate (1,116,215 cache
rows, 6,188 Stage-1 files) by the exact `(event, rounded mass)` key. No truth
is used in the tag. Efficiencies are conditional on the frozen BDT cut and
the 4.6–6.0 GeV window; they are not generated-event efficiencies.

At the `gg_ft_B_other > 0.5` threshold, nominal mass:

| BDT cut | Zbb | Zcc | Zss | Zud | B⁰ signal | Bₛ signal | B⁰→π⁰π⁰ |
|---|---:|---:|---:|---:|---:|---:|---:|
| > 0.4 | 0.8178 | 0.01491 | 0.001840 | 0.002344 | 0.9285 | 0.9279 | 0.9388 |
| > 0.9999 | 0.9579 | 0.02326 | 0/87 | 0/771 | 0.9430 | 0.9406 | 0.9527 |
| > 0.99995 | 0.9346 | 0/33 | 0/39 | 0/351 | 0.9438 | 0.9405 | 0.9534 |

Zero entries are MC statements. The 95% one-sided upper bounds used by the
projection are \(3/87=3.45\%\) (Zss, 0.9999), \(3/771=0.39\%\) (Zud, 0.9999),
\(3/33=9.1\%\) (Zcc, 0.99995), \(3/39=7.7\%\) (Zss, 0.99995) and
\(3/351=0.86\%\) (Zud, 0.99995). The central zero is never inserted as a
physical zero background.

The effect on the frozen expected yields before the π⁰/η veto is:

| BDT cut | Zbb | Zcc | Zss | Zud | total Z | reduction |
|---|---:|---:|---:|---:|---:|---:|
| frozen > 0.4 | 36.83M | 730.58M | 1.500B | 5.212B | 7.480B | — |
| tag > 0.4 | 30.12M | 10.89M | 2.76M | 12.22M | 55.98M | 134× |
| frozen > 0.9999 | 0.475M | 1.242M | 1.633M | 25.254M | 28.604M | — |
| tag > 0.9999 | 0.455M | 28.9k | \(<56.3k\) | \(<98.3k\) | \(<0.638M\) | \(\approx45×\) |
| frozen > 0.99995 | 0.237M | 0.477M | 0.732M | 11.497M | 12.943M | — |
| tag > 0.99995 | 0.221M | \(<43.4k\) | \(<56.3k\) | \(<98.3k\) | \(<0.419M\) | \(\approx31×\) |

The tag keeps about 93–94% of the reconstructed B⁰/Bₛ signal and about 95% of
the fixed B⁰→π⁰π⁰ component. The associated-jet score is weaker and is not
used in the projection. The threshold is **not an independent new tag**: the
frozen 25-input BDT already contains the ten `gg_ft_*` scores, so this measures
the additional effect of an explicit threshold on the same candidates, not a
new detector response. The tag and the π⁰/η veto are applied as a product;
their correlation is not measured.

Reproduce:

```bash
myenv/bin/python studies/calo_designs/gg_flavour_tag_background.py --workers 12
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python \
  studies/calo_designs/gg_btag_reach.py \
  --points nominal idea_crystal best allegro grainita \
  --out docs/data/gg_btag_reach_20261212.json \
  --fig studies/calo_designs/figures/gg_btag_reach_20261212.png
```

### 5.3 What is not yet a complete physical background model

The frozen likelihood is not an exhaustive radiative-B or non-Z background
cocktail. In particular:

- only B⁰ → π⁰π⁰ has a generated, selected and normalised fake template;
- B⁰ → π⁰η, ηη and Bₛ → π⁰π⁰/π⁰η/ηη are not included with measured
  templates; their current limits/values live in the reference JSON;
- B → K*γ, φγ, ργ and other radiative or partially reconstructed decays are
  not decomposed in the fit;
- photon conversion/misidentification, merged-cluster systematics, non-Z
  backgrounds and data-driven normalization are absent;
- Z fake shapes and BDT inputs remain nominal Delphes for every design;
- the light-flavour veto efficiencies are not measured.

Calling the present π⁰π⁰ component “the peaking background” would therefore be
too strong. It is one fixed feed-down component; the complete peaking and
partially reconstructed background audit remains an explicit extension.

The ordered execution plan for the remaining components is
`docs/agents/GG_FEEDDOWN_BACKGROUND_PLAN.md` (machine-readable inventory
`docs/data/gg_background_plan_20261212.json`; PI-facing summary
`gg_systematics.html`). It separates the five missing 100k neutral Stage-0
samples, the 1k MVA score pilot, truth-labelled inclusive Z → qq̄
decomposition for radiative/partially reconstructed fakes, and the measured
light-flavour/mis-ID scenarios.
### 5.4 E2 pilot mass acceptance and normalization checkpoint

`gg_feeddown_audit.py` reads the eight 1,000-event forced-mode pilot tuples.
For every mode the denominator is `eventsProcessed = 1000`. Candidate rows are
counted separately from unique `event_entry` values in the fit region,
\(4.6<m_{\gamma\gamma}<6.0\) GeV with strict boundaries. The acceptance
numerator is unique accepted events, not candidate multiplicity; errors are
binomial standard errors, with Wilson 68% intervals in the JSON. Low and high
sidebands are diagnostics only. No BDT score, BDT cut, photon veto or fitted
control-region normalization exists in this checkpoint.

| Sample | Candidate-tree events | Candidate rows | Nominal fit events | All-candidate fit efficiency | Truth-matched fit events |
|---|---:|---:|---:|---:|---:|
| B⁰ → γγ | 868 | 941 | 859 | 0.8590 ± 0.0110 | 853 |
| Bₛ → γγ | 860 | 954 | 855 | 0.8550 ± 0.0111 | 839 |
| B⁰ → π⁰π⁰ | 475 | 538 | 211 | 0.2110 ± 0.0129 | 0 |
| Bₛ → π⁰π⁰ | 524 | 605 | 241 | 0.2410 ± 0.0135 | 0 |
| B⁰ → π⁰η | 432 | 503 | 157 | 0.1570 ± 0.0115 | 0 |
| Bₛ → π⁰η | 447 | 521 | 186 | 0.1860 ± 0.0123 | 0 |
| B⁰ → ηη | 392 | 469 | 137 | 0.1370 ± 0.0109 | 0 |
| Bₛ → ηη | 440 | 530 | 156 | 0.1560 ± 0.0115 | 0 |

The zero truth-matched counts for forced π⁰/η modes are label semantics, not
zero efficiency. `gg_truth_matched` requires both photons to share a parent
with absolute PDG equal to the signal parent (`parent_pdg_abs`, 511 or 531).
All feed-down candidates instead have π⁰/η parents. The nominal fit-region
truth topology identifies 151/195 π⁰π⁰ parent rows for B⁰/Bₛ → π⁰π⁰, 112/153
π⁰η or ηπ⁰ rows for B⁰/Bₛ → π⁰η, and 101/116 ηη rows for B⁰/Bₛ → ηη. These
counts are diagnostic only; feed-down acceptance intentionally uses all
candidates, matching the frozen π⁰π⁰ treatment. Signal diagnostics use the
separate truth-matched numerator.

The same tuple contains all seven mass hypotheses (nominal and six emulated
calorimeters). Four angular design branches are absent and recorded as such;
they are not copied from their parent CLD/ALLEGRO designs. Builder counters
cover only events passing the output filter, so a full generated-event stage
cutflow is not recoverable from these tuples.

At the frozen production scenario, the B⁰ → π⁰π⁰ mass-only yield before BDT
selection is

\[
N=7.2\times10^{11}\,(1.425833858034\times10^{-6})(0.211)
=216\,612.68\pm28\,189.32_{\rm BF}\pm13\,245.89_{\rm MC}.
\]

This is **not** a replacement for the frozen BDT-selected fixed yield
8,705.571. E2 has no BDT, veto, or physical light-flavour background model
and must not enter the frozen likelihood.

Reproduce with:

```bash
myenv/bin/python -m py_compile \
  studies/calo_designs/gg_feeddown_audit.py \
  studies/calo_designs/test_gg_feeddown_audit.py
myenv/bin/python studies/calo_designs/gg_feeddown_audit.py \
  --stage1-dir outputs/studies/b2gammagamma_v5_calo_pilot/stage1 \
  --reference config/radiative_bf_reference.json \
  --production-scenarios docs/data/gg_normalization_scenarios_20261211.json \
  --out docs/data/gg_feeddown_pilot_20261211.json \
  --fig studies/calo_designs/figures/gg_feeddown_pilot.png
myenv/bin/python -m pytest -q studies/calo_designs/test_gg_feeddown_audit.py
```

Observed final test result: **12 passed in 1.10 s**. Outputs:
`docs/data/gg_feeddown_pilot_20261211.json`,
`studies/calo_designs/figures/gg_feeddown_pilot.png` (1400×770).

**E2 checkpoint and PI review note.** The six feed-down branching chains and
the 1,000-event mass-acceptance audit are implemented, with 12 passing tests.
E2 is not complete: no BDT-cut feed-down efficiency, baseline-versus-new
cutflow, control-region normalization, radiative/partially reconstructed
measurement, non-Z or photon-misID model exists yet. The mass-only yields must
not enter a likelihood fit.

The direct 100k inventory is 100 × 1,000 generated B⁰ K*γ decays and **84 ×
1,000 Bₛ K*γ decays**. The Bₛ stage-0 tasks 77–92 failed with exit code 1,
so their Stage-1 outputs are absent; normalize to 84,000 unless those chunks
are regenerated and revalidated. The available B⁰/Bₛ K*γ Stage-1 files
contain 75,964/63,543 output-filter events respectively; those tree counters
are not full generated-event stage efficiencies. Of the six neutral feed-down
modes, only B⁰ → π⁰π⁰ has a 100k B → γγ sample. The other five feed-down
modes are measured only in the 1,000-event pilot.

## 6. Historical fit, stress tests and current precision

> Subsections 6.1–6.4 preserve the 2026-12-10 Zbb-only fit and its named stress
> tests. The **current frozen reference** is the all-flavour precision selection
> in §6.5; its numbers, not the old 5.892, are the ones to quote for reach.

The Asimov data are the sum of expected components. For each design and cut the
three free normalisations are B⁰, Bₛ and total Z. The fixed π⁰π⁰ yield is not
allowed to absorb a signal or background discrepancy. The profile likelihood
gives

\[
Z=\sqrt{2\Delta\mathrm{NLL}},
\]

with the other free components profiled. The Fisher matrix gives the yield
precision. The B⁰ upper limit is the expected 95% CL bound from an Asimov data
set with the B⁰ yield set to zero. All quoted selected-point profile fits
converged.

| Design | BDT | B⁰ \(\sigma\) [MeV] | \(Z(B^0)\), no veto | \(Z(B^0)\), veto | \(Z(B_s)\), veto | \(\sigma_{B^0}/B^0\), veto | \(\sigma_{B_s}/B_s\), veto | B⁰ 95% CL UL, veto |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| nominal | 0.9999 | 139.11 | 0.553 | 0.983 | 5.415 | 101.7% | 18.48% | \(2.69\times10^{-8}\) |
| IDEA towers | 0.9999 | 139.11 | 0.556 | 0.989 | 5.441 | 101.2% | 18.39% | \(2.68\times10^{-8}\) |
| IDEA crystal | 0.99995 | 36.05 | 2.527 | 4.733 | 25.454 | 21.2% | 3.99% | \(5.59\times10^{-9}\) |
| CLD | 0.99995 | 149.37 | 0.518 | 1.009 | 5.584 | 99.1% | 17.92% | \(2.62\times10^{-8}\) |
| ALLEGRO | 0.99995 | 77.35 | 1.233 | 2.347 | 12.824 | 42.6% | 7.83% | \(1.13\times10^{-8}\) |
| GRAiNITA | 0.9999 | 59.03 | 1.687 | 3.228 | 17.845 | 31.0% | 5.63% | \(8.20\times10^{-9}\) |
| `best` | 0.9999 | 25.02 | 3.135 | 5.892 | 31.600 | 17.0% | 3.21% | \(4.49\times10^{-9}\) |

For `best` with the veto, the absolute statistical precisions are approximately
\(2.30\times10^{-9}\) on the B⁰ branching fraction and
\(9.52\times10^{-9}\) on the Bₛ branching fraction. For nominal they are
\(1.38\times10^{-8}\) and \(5.48\times10^{-8}\), respectively.

**Theory versus achievable statistical precision.** At `best`, the 17.0% B⁰
and 3.21% Bₛ statistical uncertainties are both smaller than the current
\(+92/-55\%\) and \(+61/-54\%\) theory uncertainties. A Bₛ measurement would
already be theory-limited under these assumptions; a B⁰ observation remains
statistically much harder, and its 17% precision is conditional on the ideal
calorimeter, the veto and the background model. At IDEA crystal the Bₛ
statistical precision is 3.99%, still well below the present theory spread. The
physics programme must reduce both experimental and theoretical uncertainties;
better detector resolution alone does not update the SM prediction.

### 6.1 E4 test-only signal validation

#### Question and exact comparison

The frozen signal efficiency and DSCB templates used every truth-matched
candidate in the same production as the γγ BDT training. E4 isolates the
training contamination: only B⁰/Bₛ signal efficiency and signal lineshape
change; the frozen Z → qq background, fixed B⁰ → π⁰π⁰ yield/template,
production, veto factors and fit remain identical. This is a new test-only
comparison, not a retraining, a new selection, or a replacement baseline. The
`test_only_signal_scenario_not_frozen` label is intentional.

Split membership reproduces `train_mode_bdt.split_code(20261205, sample, file
basename, event_entry)`. It uses `event_entry`, not `input_entry`, and the
hash is evaluated over every generated input event in each Stage-1 file. The
exact generated denominators are:

| Sample | Generated | Train | Validation | Test |
|---|---:|---:|---:|---:|
| B⁰ → γγ | 100,000 | 49,905 | 25,072 | 25,023 |
| Bₛ → γγ | 100,000 | 50,273 | 24,725 | 25,002 |
| B⁰ → π⁰π⁰ | 100,000 | 49,890 | 25,090 | 25,020 |

The test denominators are exact hash counts, not 25% of production and not
candidate rows. The Stage-1 map for `sig_v5_calo_v3_gg` uses `(sample,file,
event row,event_entry,candidate_slot,gg_mass,truth)`: `(sample,file,event,
mass_nominal == gg_mass)` maps one-to-one to the frozen candidate cache, and
`(sample,file,event_entry,candidate_slot)` maps one-to-one to stored BDT test
scores. Here `event` is a candidate-row index; it is not `event_entry`. A
post-filter `cumcount()` is invalid because the frozen cache was filtered
before storage.

All 214,601 frozen signal-cache rows match, with zero truth discrepancies.
All 42,248 stored signal rows map one-to-one and carry test membership. The
42,229 common rows differ by at most \(5.126\times10^{-6}\) in BDT score
(mean \(1.21\times10^{-10}\)), with zero threshold discordances. The 19
stored-only candidates have scores below 0.05 and were removed by the frozen
collector. E4 retains the recomputed frozen-v3 scores; stored scores are a
validation input, not a silent replacement. A ten-feature comparison of
`sig_v5_mva_gg` and `sig_v5_calo_v3_gg` found differences only at the
\(4.1\times10^{-6}\)–\(7.8\times10^{-6}\) level, so the frozen-v3
recomputed score remains the consistent choice.
#### Native-dtype DSCB treatment and diagnostics

The frozen DSCB fitter receives the native mass-column dtype. Converting the
float32 test masses to float64 changes median/percentile initialization and
moves weakly constrained fits: nominal BDT > 0.9995 B⁰ sigma is
124.4678977 MeV with native input versus 129.7460516 MeV after float64
conversion. E4 preserves native input. A restart of the same objective is a
stationarity diagnostic only; restart parameters never replace the frozen
shape. All 308 B⁰/Bₛ signal templates (two per design/cut) are finite and
normalized. Forty-five initial DSCB convergence flags are false; every one
has `restart_stable=True`. The largest restart NLL improvement is 9.2724678, for
`allegro_ang0p8` BDT > 0.9995 Bₛ. At nominal BDT > 0.9995 the B⁰ restart
improvement is 1.4832807. Every profile fit converged.

#### Test-only working points and scan

The frozen working-point comparison (all values use the named
`pi0_0p2_eta_1p0` veto scenario):

| Design | BDT | Frozen Z(B⁰) | Test Z(B⁰) | Frozen Z(Bₛ) | Test Z(Bₛ) | Test σ B⁰ [MeV] | Test B⁰ UL | Test σ(B⁰)/B⁰ | Test σ(Bₛ)/Bₛ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `nominal` | 0.9999 | 0.982941 | 0.932212 | 5.41469 | 5.140466 | 141.4065 | 2.841e-08 | 107.2805% | 19.4608% |
| `idea_delphes` | 0.9999 | 0.988687 | 1.000709 | 5.44096 | 5.391603 | 137.7496 | 2.6466e-08 | 99.9370% | 18.5568% |
| `idea_crystal` | 0.99995 | 4.733067 | 4.784272 | 25.45413 | 25.616235 | 36.1585 | 5.5281e-09 | 20.9636% | 3.9646% |
| `cld` | 0.99995 | 1.008773 | 1.000846 | 5.58392 | 5.544151 | 149.3284 | 2.6452e-08 | 99.9280% | 18.0490% |
| `allegro` | 0.99995 | 2.347407 | 2.325862 | 12.82384 | 12.769809 | 80.0892 | 1.1378e-08 | 43.0268% | 7.8608% |
| `grainita` | 0.9999 | 3.228255 | 3.235782 | 17.84523 | 17.761608 | 59.6850 | 8.1804e-09 | 30.9339% | 5.6592% |
| `best` | 0.9999 | 5.892416 | 5.939579 | 31.59959 | 31.470524 | 25.0436 | 4.4536e-09 | 16.8864% | 3.2265% |
| `cld_ang0p8` | 0.99995 | 0.994489 | 0.966244 | 5.49285 | 5.339944 | 150.4096 | 2.7399e-08 | 103.5068% | 18.7372% |
| `cld_ang4` | 0.99995 | 0.987308 | 0.972100 | 5.45885 | 5.377960 | 154.4202 | 2.7235e-08 | 102.8833% | 18.6045% |
| `allegro_ang0p8` | 0.99995 | 2.363942 | 2.432281 | 12.87900 | 13.201274 | 76.6180 | 1.088e-08 | 41.1465% | 7.6068% |
| `allegro_ang4` | 0.99995 | 2.203996 | 2.181645 | 11.93676 | 11.750640 | 81.4445 | 1.213e-08 | 45.8658% | 8.5388% |

Only `best` reaches test-only \(Z(B^0)\ge5\). The global scan maxima for B⁰ are
5.939579 (\(Z(B_s)=31.470524\)) at `best` BDT 0.9999; the minimum test-only B⁰
upper limit is \(4.450437\times10^{-9}\) at `best` BDT 0.99995. The frozen
working point remains preferred for final reporting: switching `best` to
0.99995 improves the UL by only 0.07% while reducing \(Z(B_s)\). Nominal and
`cld_ang4` prefer the next-lower cut (0.9998 and 0.9999), but gain less than
0.005 in \(Z(B^0)\) and provide no evidence for a selection change. No-veto
results remain below 5σ for every design.

Reproduce the complete native scan and its 11 designs/154 cut combinations
with:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
myenv/bin/python studies/calo_designs/gg_test_split_validation.py \
  --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \
  --keys /tmp/rquaglia@cern.ch/gg_sm_reach/v3_candidate_keys.parquet \
  --scores-test /tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg/scores_test.parquet \
  --frozen-json docs/data/gg_sm_reach_20261210.json \
  --out docs/data/gg_test_split_validation_20261211.json \
  --fig studies/calo_designs/figures/gg_test_split_validation.png
myenv/bin/python -m pytest -q studies/calo_designs/test_gg_test_split_validation.py
```

Observed native scan: exit 0 in 403.95 s, log
`/tmp/rquaglia@cern.ch/e4_scan_native.log`. Tests: **16 passed in 8.66 s**.
Figure: `studies/calo_designs/figures/gg_test_split_validation.png`.

#### E4 limitations and PI review note

- Only B⁰/Bₛ signal efficiency and DSCB use test events; Z → qq remains the
  frozen test-slice/soft sample.
- B⁰ → π⁰π⁰ yield/template remain frozen, so that component's training
  contamination is not removed.
- The veto remains the frozen factorised scenario, not PI-endorsed.
- Reduced-statistics tails and Asimov errors must be compared, not assumed
  equivalent; optimizer flags are retained as diagnostics.
- The E3 response closure uses one chunk and truth-level emulations; its DSCB
  tails are not usable and no regenerated alternative is validated.
- The E5 output is an Asimov pilot with no control region or new peaking
  component; its response priors are hypotheses and its toys do not calibrate
  coverage.
- No retraining, new flavour-tag requirement, detector systematics or E5
  nuisance fit is part of E4.

**Review decision requested:** keep the frozen working points and the frozen
2026-12-10 baseline. E4 does not justify a selection change or a replacement
E5 input. A future `gg_ft_B_other`/`gg_ft_B_associated` requirement remains a
new named scenario, measured on all four Z flavours.

### 6.2 E5 simultaneous likelihood checkpoint

**Status 2026-12-12 (pilot, not frozen).** `gg_simultaneous_fit.py` rebuilds
the frozen B⁰/Bₛ DSCB templates, selection efficiencies, fixed π⁰π⁰ template
and Z-flavour exponentials from the frozen candidate cache. It reproduces the
frozen numbers first, then adds named nuisance groups. The output is
`docs/data/gg_simultaneous_fit_20261212.json`.

The frozen closure covers all 11 designs at their frozen best BDT cuts: 71
metrics per point, zero failures and maximum relative deviation
\(3.5\times10^{-7}\). The frozen \(Z(B^0)\), \(Z(B_s)\), Fisher yields and
upper limit are therefore recovered, not replaced. The nuisance model has six
groups: production (\(B(Z\to b\bar b)\), \(f_d\), \(f_s\) with the HFLAV
\(\rho=-0.633\)); Z-flavour fractions; finite-MC Z yields; finite-MC
exponential slopes; the measured \(B(B^0\to\pi^0\pi^0)\) and its MC
efficiency; and a common signal mass/resolution response. The response priors
are hypothesis-only (0.1% mass scale, 10% resolution), not a detector
calibration. No control region, data-driven sideband or new peaking component
is included.

| Design, veto | Frozen \(Z(B^0)\) | E5 \(Z(B^0)\) | Frozen \(Z(B_s)\) | E5 \(Z(B_s)\) | Frozen \(\sigma_{B^0}/B^0\) | E5 \(\sigma_{B^0}/B^0\) | Frozen \(\sigma_{B_s}/B_s\) | E5 \(\sigma_{B_s}/B_s\) | E5 expected UL |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| nominal | 0.983 | 0.787 | 5.415 | 4.472 | 101.7% | 125.9% | 18.48% | 27.08% | \(3.33\times10^{-8}\) |
| CLD | 1.009 | 0.862 | 5.584 | 4.794 | 99.1% | 114.9% | 17.92% | 26.03% | \(3.02\times10^{-8}\) |
| IDEA crystal | 4.733 | 3.499 | 25.454 | 14.657 | 21.2% | 26.5% | 3.99% | 9.64% | \(6.92\times10^{-9}\) |
| `best` | 5.892 | 5.496 | 31.600 | 16.845 | 17.0% | 18.1% | 3.21% | 8.98% | \(4.78\times10^{-9}\) |

The E5 Bₛ precision is dominated by the 8% HFLAV \(f_s\) prior and the
common response term, not by the mass resolution alone. At `best` the
first-order error on \(\ln(\mathcal{B}_s/\mathcal{B}^0)\) rises from 17.3% to 20.3%; the B⁰
precision moves only from 17.0% to 18.1%. The response term alone changes
\(Z(B^0)\) from 5.892 to 5.699 and \(Z(B_s)\) from 31.600 to 16.901;
adding all groups gives 5.496 and 16.845. For IDEA crystal the response term
alone reduces \(Z(B^0)\) from 4.733 to 3.582 and all groups give 3.499. The
5.496 value for `best` is **not** the frozen 5σ benchmark: it is a
nuisance-enabled Asimov scenario with an incomplete background model.

Forty toys per point were run. At `best`, the nominal-auxiliary B⁰ Wald
coverage is 25/40 and Bₛ 37/40; the fluctuating-auxiliary B⁰ is 24/40 and Bₛ
26/40. At low-count nominal, 2–4 constrained fits hit `max_iterations`, and
13–32 fits per point are only loosely converged. These toys do not calibrate
the discovery or limit convention, and the low tails are not a coverage
result. No new peaking background or control-region constraint is present;
E2 mass-only rates are deliberately not inserted as BDT-selected predictions.

**PI review note.** Question: how much of the frozen design reach survives
the correlated production, finite-MC, π⁰π⁰ and response nuisances?
Assumption: Asimov data, frozen templates and efficiencies, the existing
factorised veto, and hypothesis-only response priors. Comparison: same 11
points with nuisances disabled and enabled; 40 toys at each point. Effect:
`best` falls from \(Z(B^0)=5.892\) to 5.496 and \(Z(B_s)=31.600\) to 16.845;
IDEA crystal falls from 4.733 to 3.499 for B⁰; Bₛ precision is driven by the
8% \(f_s\) prior. Limitation: no control region, new peaking component or
coverage calibration. Proposed next step: keep the frozen baseline and do not
quote the constrained 5.496 as a 5σ result until E2 and the response prior are
complete.

Reproduce:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python \
  studies/calo_designs/gg_simultaneous_fit.py \
  --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \
  --frozen-json docs/data/gg_sm_reach_20261210.json \
  --points nominal idea_delphes idea_crystal cld allegro grainita best \
           cld_ang0p8 cld_ang4 allegro_ang0p8 allegro_ang4 \
  --toys 40 --seed 20261211 \
  --out docs/data/gg_simultaneous_fit_20261212.json
```

### 6.3 Projected precision on the LCDA inverse-moment ratio

Let \(R_{\gamma\gamma}=\mathcal{B}(B_s\to\gamma\gamma)/\mathcal{B}(B^0\to\gamma\gamma)\)
and \(r_\lambda=\lambda_{B_d}/\lambda_{B_s}\) at a common LCDA scale.
[Shen, Wang and Wei, Eq. (170) of arXiv v1](https://arxiv.org/html/2009.02723#S6.E170)
give \(R_{\gamma\gamma}\simeq33.80\,r_\lambda^2\) at leading order in their
tagged-coherent time-integrated convention. The coefficient contains the
lifetime, mass, CKM and decay-constant ratios and the mixing factor. For the
experimental untagged ratio, use the time acceptance and mixing convention in
§2 rather than applying the tagged coefficient unchanged.

At fixed efficiencies and production fractions,
\(\operatorname{var}(\ln R)=C_{dd}+C_{ss}-2C_{ds}\), with \(C\) the joint
covariance of log branching fractions. The leading-order fractional error on
\(r_\lambda\) is half that on \(R\). Rebuilding the frozen templates and
inverting the three-yield Fisher matrix reproduced both individual statistical
errors; the frozen Asimov BF ratio is 21.92. The selected-point projections
retain the proposed `pi0_0p2_eta_1p0` veto:

| Design | BDT | Yield correlation | BF ratio stat. | Inverse-moment ratio stat. | Inverse-moment ratio stat. + fragmentation |
|---|---:|---:|---:|---:|---:|
| `best` | 0.9999 | +0.0066 | 17.30% | 8.65% | 9.79% |
| `idea_crystal` | 0.99995 | −0.1711 | 22.22% | 11.11% | 12.02% |

In converting the yield ratio to \(R\), \(N_Z\) and the common Z→bb fraction
cancel. The external \(f_d/f_s\) ratio contributes 9.18% to \(R\)
(4.59% to \(r_\lambda\)) using the correlated HFLAV inputs in E1 and treating
fragmentation as independent of the frozen yield fit. The 2020 paper finds
10–20% departures from the leading-power BF-ratio scaling from subleading
corrections: a 5–10% scale on \(r_\lambda\), not an independent Gaussian error.
The numbers exclude relative efficiency, detector/background systematics,
veto modelling and a joint theory fit. The extraction requires correlated
variations of the two amplitudes with \(r_\lambda\) free, not the quadrature
sum of two published SM BF errors that already vary the inverse moments.

As a sensitivity check only, setting the Zud template to zero while keeping
every other template, yield, veto factor and efficiency unchanged gives
3.05% (`best`) and 3.95% (`idea_crystal`) statistical precision on
\(r_\lambda\), or 5.51% and 6.06% including the same fragmentation input.
This counterfactual does not model the b-tag selection: it ignores signal
loss, changes to other flavour backgrounds, and the finite Zud leakage
bound. It is not a revised reach.

**Measured explicit-tag scenario (new, not frozen).** `gg_btag_reach.py`
applies the measured `gg_ft_B_other > 0.5` efficiencies to the frozen yields
and reruns the E5 Fisher/Asimov model with all nuisance groups disabled. Signal
and background **templates are unchanged**; this is a tag-efficiency-scaled
projection, not a regenerated selection or a new fit. Zero tag survivors are
replaced by the \(3/n\) one-sided upper bound in the projection. The external
9.18% \(f_d/f_s\) term is included in the quoted \(r_\lambda\) total.

| Design | BDT | Frozen \(Z(B^0)\) | Tagged \(Z(B^0)\) | Frozen \(Z(B_s)\) | Tagged \(Z(B_s)\) | Frozen \(\sigma(r_\lambda)\) | Tagged \(\sigma(r_\lambda)\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| nominal | 0.9999 | 0.98 | 5.21 | 5.41 | 30.83 | 59.2% | 12.0% |
| IDEA towers | 0.9999 | 0.99 | 5.27 | 5.44 | 31.18 | 58.8% | 11.9% |
| IDEA crystal | 0.99995 | 4.73 | 21.86 | 25.45 | 109.48 | 12.0% | 5.3% |
| CLD | 0.99995 | 1.01 | 4.52 | 5.58 | 25.75 | 57.7% | 13.6% |
| `best` | 0.9999 | 5.89 | 35.05 | 31.60 | 165.03 | 9.8% | 4.9% |
| ALLEGRO | 0.99995 | 2.35 | 10.18 | 12.82 | 56.39 | 24.5% | 7.3% |
| GRAiNITA | 0.9999 | 3.23 | 16.93 | 17.85 | 95.82 | 17.7% | 5.7% |

The gain is driven by rejecting the Zud/charm combinatorics while retaining
the opposite-hemisphere b hadron in signal events. It is not a free
improvement: the tag threshold is applied to the same frozen candidates whose
BDT already uses the `gg_ft_*` inputs, the tag–veto correlation is not
measured, no data/MC tag scale factor exists, and no background-shape change
is modelled. The 3/n upper-bound replacement keeps the zero-survivor
projection conservative. At the few-percent level the theory subleading
corrections (10–20% on the BF-ratio scaling) and the untagged/time-acceptance
convention dominate; the tag projection is a detector/selection sensitivity,
not a theory extraction.

### 6.4 Profile-likelihood toy pseudo-experiments (new, not frozen)

The frozen reach is an **Asimov** calculation: the pseudo-data are the exact
expected bin counts, with no Poisson fluctuation. The profile likelihood on
that dataset returns the median expected significance or limit in the
asymptotic regime; it is a property of the model, not of one experiment. A
toy pseudo-experiment draws integer counts from the same 70-bin expectation
and asks what a single experiment would look like.

`gg_toy_fit.py` rebuilds the frozen `best`, BDT > 0.9999,
`pi0_0p2_eta_1p0` templates and fits

\[
\mu_i = N(B^0)T_i^{B^0} + N(B_s)T_i^{B_s} + N(Z)T_i^Z
      + N(\pi^0\pi^0)T_i^{\pi^0\pi^0},
\]

with \(N(B^0)\), \(N(B_s)\) and the total \(Z\) normalisation floating and the
fixed \(\pi^0\pi^0\) component at its expected yield. For a B⁰ signal strength
\(\mu\), the test statistic is

\[
q_\mu=-2\ln\frac{L(\mu,\hat{\hat\theta})}{L(\hat\mu,\hat\theta)},
\]

with \(N(B_s)\) and \(N(Z)\) profiled. The 95% CL upper limit is the crossing
\(q_\mu=1.96^2=3.841\), the same asymptotic convention as the frozen reach.
This is **not** a full toy-calibrated CL\(_s\) result, not an E5 nuisance fit
and not a measurement.

The Asimov fit closes exactly to the frozen result:
\(Z(B^0)=5.892416\), \(Z(B_s)=31.599593\), and the B⁰-absent limit is
\(4.493696\times10^{-9}\) (1,438.28 B⁰ events). One SM Poisson toy gives
\(B^0=4,082\pm736\), \(B_s=24,395\pm760\), \(Z(B^0)=5.560\) and
\(Z(B_s)=32.607\), with \(\chi^2/\mathrm{d.o.f.}=1.000\) and pull RMS 0.978.
One background-only toy gives \(B^0=302\pm733\), \(B_s=23,018\pm759\) and a
pseudo-observed limit of \(5.437\times10^{-9}\) (1,740 events).

| Quantity | Asimov | 500 SM toys, median [68% band] | 500 B-only toys, median [68% band] |
|---|---:|---:|---:|
| \(Z(B^0)\) | 5.892 | 6.011 [5.020, 7.054] | — |
| 95% CL UL on \(\mathcal{B}(B^0\to\gamma\gamma)\) | \(4.494\times10^{-9}\) | — | \(4.590\times10^{-9}\) [\(2.920,6.716\)]\(\times10^{-9}\) |

The selected SM toy is a normal Poisson fluctuation; the ensemble median, not
the single toy, is the expected sensitivity. The B-only ensemble is the
distribution to quote if no B⁰ signal is observed. The selected toy limit
(5.44) lies inside the 68% band; it is not a measurement.

Outputs: `docs/data/gg_toy_fit_20261212.json`,
`studies/calo_designs/figures/gg_toy_sm_fit_20261212.png`,
`gg_toy_limit_fit_20261212.png` and `gg_toy_ensemble_20261212.png`.
Reproduce with:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python \
  studies/calo_designs/gg_toy_fit.py \
  --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \
  --out docs/data/gg_toy_fit_20261212.json \
  --figdir studies/calo_designs/figures --toys 500 --seed 20261212
```

The toy model uses the frozen templates and the frozen fit convention. It does
not include E5 nuisances, detector systematics, background-shape uncertainty
or a regenerated detector response; those remain separate named scenarios.

### 6.5 Frozen all-flavour reference and the precision-versus-limit boundary (2026-12-12)

The 2026-12-10 BDT trained only against Zbb and is retained as history. The
current frozen reference trains on the same Stage-1 candidates with **all four**
Z -> qqbar classes in the background: 764,504 Zbb, 160,985 Zcc, 212,120 Zss and
352,308 Zud training candidates (plus 42,147 B0 -> gamma gamma and 42,489 Bs ->
gamma gamma). Each flavour has equal total training weight; the signal total
equals the sum of the background weights. The ten `gg_ft_*` inputs are five
candidate-jet and five other-jet scores. For each design the reference cut minimizes the expected
σ(ln(Bs/B0)) among cuts with Z(B0) >= 5; otherwise the maximum-significance cut
is used and the result is a limit. This is the **full-information frozen
reference**, not a named side scenario.

The test split is event-hash-disjoint: 382,282 Zbb, 79,791 Zcc, 105,369 Zss,
176,273 Zud, 21,157 B0 and 21,091 Bs candidates. At 99% signal efficiency the
background efficiencies are 0.125% (Zbb), 0.147% (Zcc), 0.032% (Zss) and
0.061% (Zud); the frozen Zbb-only model keeps 6.5--13.5% of the light flavours
at the same signal efficiency. The tag alone (`gg_ft_B_other > 0.5`) keeps
92.8% of signal and 0.27% of Zud. The residual background is therefore mostly
Zbb plus combinatorial, not a light-flavour background.

At the nominal reference point (0.9995), the 807/6/1/1 raw Zbb/Zcc/Zss/Zud
candidates in the fit range give 1.930M/86.7k/18.8k/32.8k weighted candidates
before the veto. At 0.9998 neither Zss nor Zud has a survivor. The central
templates for those flavours are omitted, not demonstrated to have zero
physical yield; the fit has no finite-MC uncertainty for them.

The working point is the vetoed `pi0_0p2_eta_1p0` scenario, with the per-design
precision cut; all values are expected Asimov sensitivities, not measurements.

| design | best BDT | Z(B0) no veto | Z(B0) veto | sigma(B0)/B0 | sigma(Bs)/Bs | sigma(R)/R | sigma(r_lambda)/r_lambda | regime |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| nominal | 0.9995 | 3.96 | 6.20 | 16.2% | 2.59% | 20.6% | 10.3% | precision with veto |
| IDEA towers | 0.9995 | 3.99 | 6.24 | 16.0% | 2.55% | 20.5% | 10.2% | precision with veto |
| IDEA crystal | 0.9998 | 17.14 | 29.21 | 3.6% | 0.77% | 10.0% | 5.0% | precision |
| CLD | 0.9999 | 3.32 | 5.56 | 18.0% | 2.81% | 22.5% | 11.3% | precision with veto |
| ALLEGRO | 0.9998 | 7.84 | 12.92 | 7.8% | 1.34% | 12.7% | 6.4% | precision |
| GRAiNITA | 0.9998 | 11.41 | 18.82 | 5.4% | 1.00% | 11.0% | 5.5% | precision |
| best | 0.9998 | 22.07 | 38.99 | 2.8% | 0.69% | 9.6% | 4.8% | precision |

Without the veto at the same reference cuts, nominal IDEA, IDEA towers and CLD
fall below the study's 5σ discovery benchmark. Their B⁰-absent expected
upper limits are respectively 6.66, 6.62 and 7.93 × 10⁻⁹ (asymptotic).
The ratio precision is not quoted for those no-veto projections.

The ratio uses

\[
R_{\gamma\gamma}=\frac{\mathcal B(B_s\to\gamma\gamma)}{\mathcal B(B^0\to\gamma\gamma)}
\simeq 33.80\,r_\lambda^2,\qquad
\frac{\sigma(r_\lambda)}{r_\lambda}=\frac12\frac{\sigma(R_{\gamma\gamma})}{R_{\gamma\gamma}},
\]

with the external HFLAV f_d/f_s term (9.18% on R, 4.59% on r_lambda) added in
quadrature. The statistical term is the Fisher covariance of the two signal
strengths including their correlation. The numbers exclude detector,
background-shape, tag-calibration, veto-modelling and theory-fit systematics.
The leading-power relation has 10--20% subleading corrections, i.e. a 5--10%
scale on r_lambda. The ROC uses a disjoint event-hash test split, but the yield
and shape scan uses all stored Zcc/Zss/Zud candidates, including training events,
and does not hold out the signal. The light-flavour samples also passed the old
storage cut. The detector designs share BDT inputs and differ through emulated
mass response and the named veto.

Provenance: `docs/data/gg_flavour_bdt_20261212.json`,
`docs/data/gg_sm_reach_20261212.json`,
`docs/data/gg_flavour_ratio_20261212.json`;
`studies/mva/train_gg_flavour_bdt.py`,
`studies/calo_designs/gg_sm_reach.py`,
`studies/calo_designs/gg_flavour_ratio.py`; deck
`presentations/b0_gammagamma_flavour_20261212/`.

### 6.6 Reproducible B⁰→π⁰π⁰ rejection stress and merge/split input (2026-12-18)

The `B0 -> pi0 pi0` stress table in the 2026-12-18 deck is now reproducible
from `studies/calo_designs/gg_pi0pi0_rejection.py` into
`docs/data/gg_pi0pi0_rejection_20261218.json`. It reuses the all-flavour
candidate cache, production normalisation, frozen reference cuts and
`gg_sm_reach.asimov` profile-likelihood model. The baseline reproduces the
frozen `gg_sm_reach_20261212.json` `Z(B0)` values with maximum absolute
difference `0.0`.

| design | cut | Z(B0) current | Z(B0), π⁰π⁰=0 | max π⁰π⁰ scale for 5σ | no-veto Z(B0), π⁰π⁰=0 |
|---|---:|---:|---:|---:|---:|
| nominal | 0.9995 | 6.20 | 6.69 | 5.2× | 4.05 |
| IDEA towers | 0.9995 | 6.24 | 6.74 | 5.4× | 4.08 |
| IDEA crystal | 0.9998 | 29.21 | 29.78 | 1,646× | 17.24 |
| CLD | 0.9999 | 5.56 | 5.81 | 4.1× | 3.36 |
| ALLEGRO | 0.9998 | 12.92 | 13.32 | 182× | 7.91 |
| GRAiNITA | 0.9998 | 18.82 | 19.41 | 465× | 11.50 |
| best | 0.9998 | 38.99 | 39.57 | 3,364× | 22.16 |

The forced `B0 -> pi0 pi0` truth pairs are mostly resolved:
1.5% merged / 97.3% resolved for the reference response; about 27.2% of
forced pairs are vetoable under the named partner condition (designs
27.2--28.8%). The merged component cannot be removed by the pair veto, so the
frozen fit keeps the π⁰π⁰ yield unscaled as a conservative fixed peaking
background. The JSON also records an illustrative pair-survival scaling
(`1 - vetoable_fraction`) as a stress scenario, not as a frozen correction.
At PDG normalisation, removing π⁰π⁰ raises Z(B0) by only +0.25 to +0.60;
without the named veto nominal IDEA, IDEA towers and CLD stay below 5σ even
with π⁰π⁰ removed. The threshold is set by the Z→qq neutral-fake veto, not by
the fixed π⁰π⁰ component. The `yields_by_flavour_pre_veto` field records the
Zbb/Zcc/Zss/Zud composition behind the total Z yield, and `bf_scenarios`
records the expected yields and Z values for 0.5×, 1×, 2× and 5× SM B⁰→γγ.
Nominal IDEA, IDEA towers and CLD tolerate fixed π⁰π⁰ scales of 5.19, 5.37
and 4.15× respectively (4.1–5.4×).

Full Asimov metrics with the fixed π⁰π⁰ component set to zero (signal and
Z-background yields unchanged) are:

| design | Z(B0) nom | Z(B0), π⁰π⁰=0 | Z(Bs) nom | Z(Bs), π⁰π⁰=0 | σ(B0)/B0 (0) | σ(Bs)/Bs (0) | UL B0 (0) |
|---|---:|---:|---:|---:|---:|---:|---:|
| nominal | 6.20 | 6.69 | 39.51 | 41.66 | 15.0% | 2.46% | 3.91×10⁻⁹ |
| IDEA towers | 6.24 | 6.74 | 40.03 | 42.19 | 14.9% | 2.43% | 3.88×10⁻⁹ |
| IDEA crystal | 29.21 | 29.78 | 165.04 | 165.82 | 3.55% | 0.77% | 8.57×10⁻¹⁰ |
| CLD | 5.56 | 5.81 | 36.56 | 37.67 | 17.2% | 2.73% | 4.48×10⁻⁹ |
| ALLEGRO | 12.92 | 13.32 | 80.73 | 81.83 | 7.59% | 1.32% | 1.94×10⁻⁹ |
| GRAiNITA | 18.82 | 19.41 | 115.78 | 116.91 | 5.28% | 0.99% | 1.33×10⁻⁹ |
| best | 38.99 | 39.57 | 199.72 | 200.48 | 2.77% | 0.69% | 6.33×10⁻¹⁰ |

The `pi0pi0_zero` object in JSON holds the complete Asimov output for this
scenario, including `sigma_N`, `sigma_log_ratio`, `r_lambda_stat`,
`ul_events_B0` and scaled yields.

### Expected yields at 10¹² / 6×10¹² / 10×10¹² Z and MC reach

The frozen normalisation is N_Z = 6×10¹². The literal `10e12` = 10×10¹² =
10¹³ scaling multiplies frozen yields by 10/6 = 1.6667; per 10¹² divide by
6. `N_Z B(Z→bb) = 9×10¹¹` events. Expected yields at 6×10¹² (π⁰π⁰=0) and
the same Z background at 10¹³ are:

| design | B0 (6e12) | Bs (6e12) | Zbb part (6e12) | Z total (6e12) | Zbb part (10e12) | Z total (10e12) | raw fit survivors | MC stat total (Zbb) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| nominal | 6,123 | 34,578 | 470,458 | 504,153 | 784,097 | 840,256 | 815 | 4.1% (3.5%) |
| IDEA towers | 6,117 | 34,550 | 470,458 | 504,153 | 784,097 | 840,256 | 815 | 4.1% (3.5%) |
| IDEA crystal | 5,999 | 33,489 | 377,159 | 388,710 | 628,598 | 647,850 | 587 | 4.4% (4.1%) |
| CLD | 4,637 | 27,096 | 197,579 | 203,337 | 329,299 | 338,896 | 410 | 5.2% (5.0%) |
| ALLEGRO | 5,650 | 32,114 | 322,354 | 332,227 | 537,257 | 553,712 | 587 | 4.4% (4.1%) |
| GRAiNITA | 5,651 | 32,131 | 319,887 | 329,684 | 533,145 | 549,474 | 587 | 4.4% (4.1%) |
| best | 6,061 | 33,725 | 384,040 | 395,802 | 640,067 | 659,671 | 587 | 4.4% (4.1%) |

Per 10¹² Z, divide the 6×10¹² columns by 6: nominal B0 = 1,020, Bs =
5,763, Z total = 84,026 (Zbb 78,410), fixed π⁰π⁰ = 18,268. At the literal
`10e12` = 10¹³ scaling (×10/6), nominal B0 = 10,205, Bs = 57,630, Z total =
840,256 (Zbb 784,097); per-design 10¹³ signal and background are in the
table above. The JSON also
stores `scaled_yields`, `scaled_yields_pi0pi0_zero`,
`scaled_yields_by_flavour` and `yields_by_flavour_post_veto`. The legacy
`yields["zbb"]` key in the reach JSON is the **total Z background**
(Zbb+Zcc+Zss+Zud), not only the Zbb component.

Processed event accounting:

- Z→bb: 438,738,637 rows read (43,959,184 slice + 394,779,453 soft),
  405,769,249 effective events after the 25% slice test-split ×4 weight;
  6,198 files total. Only 0.045% of the frozen Tera-Z Zbb production
  (9×10¹¹) is processed.
- Z→cc / Z→ss / Z→ud: 49,963,005 / 49,863,503 / 49,824,226 candidates.
- Signal generated: 100,000 B0→γγ, 100,000 Bs→γγ, 100,000 B0→π⁰π⁰.

More MC does **not** reduce the physical Z background; it reduces the
statistical uncertainty on its estimate and the fit-tail shape. At the
reference cut the nominal fit window has 815 raw Z candidates (807 Zbb),
giving 4.1% total MC statistical uncertainty (3.5% on Zbb). To reduce that
MC uncertainty by 10× (one order) needs 100× events = 4.06×10¹⁰ effective
Zbb events (4.39×10¹⁰ rows read), 4.5% of the frozen Tera-Z Zbb sample.
Reducing it by 100× needs 10⁴× events = 4.5× the entire Tera-Z Zbb sample;
impossible with inclusive Tera-Z alone and requires filtered or
importance-sampled high-BDT production. At BDT 0.9999 the nominal expected Z
background is 248,762 with 410 raw survivors and Z(B0) = 5.60; at 0.99998 it
is 67,054 with 118 raw survivors and Z(B0) = 3.20 (fixed π⁰π⁰). Thus another
order of magnitude in physical background rejection already pushes nominal
below 5σ with the current discriminant; it needs a better discriminant and
more selected-region MC, not only a larger inclusive sample.

The all-truth container-emulation update (`truth_pool="all"`, 2026-12-18)
does not change the frozen reach numbers; it changes only the photon pool
used when emulating a lower-threshold design. The closure and closure-audit
JSONs are listed in `docs/CALO_CONTAINER_EMULATION_2026-12-17.md` section 6.

## 7. Named veto scenario and its limits

`pi0_0p2_eta_1p0` rejects a candidate when a π⁰ partner exceeds 0.2 GeV or an
eta partner exceeds 1.0 GeV. Its status is:

- signal and Zbb scale factors: measured;
- Zcc/Zss/Zud scale factors: **assumed equal to Zbb by factorisation**;
- factor measurement: BDT > 0.4, then factorised to the selected tighter cut;
- B⁰ → π⁰π⁰ yield: deliberately unchanged; the 2026-12-18 stress test
  (`docs/data/gg_pi0pi0_rejection_20261218.json`) shows the frozen reach
  tolerates a 4.1–5.4× larger fixed yield in nominal/IDEA towers/CLD and far
  more in the high-resolution designs, so no measured π⁰π⁰ veto is required
  for 5σ;
- PI endorsement: pending.

The frozen analysis also has no explicit `gg_ft_B_other` or
`gg_ft_B_associated` requirement. Either would be a **new named selection
scenario**, with baseline-versus-tag cutflows and signal/mistag efficiencies
measured on all four Z flavours. It must not retroactively change the frozen
reach numbers.

## 8. Reproduction and provenance

### Frozen collection and fit (full analysis, not a presentation rebuild)

From the repository root:

```bash
myenv/run python studies/calo_designs/gg_sm_reach.py collect --zqq \
  --out /tmp/gg_all_flavour_20261212/cands.parquet --workers 24
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  myenv/run python studies/calo_designs/gg_sm_reach.py analyze \
  --cands /tmp/gg_all_flavour_20261212/cands.parquet \
  --out docs/data/gg_sm_reach_20261212.json \
  --fig studies/calo_designs/figures/gg_sm_reach_20261212.png
myenv/bin/python studies/calo_designs/gg_flavour_ratio.py \
  --reach docs/data/gg_sm_reach_20261212.json \
  --out docs/data/gg_flavour_ratio_20261212.json \
  --fig studies/calo_designs/figures/gg_flavour_ratio_20261212.png
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  myenv/bin/python studies/calo_designs/gg_pi0pi0_rejection.py \
  --out docs/data/gg_pi0pi0_rejection_20261218.json \
  --fig studies/calo_designs/figures/gg_pi0pi0_rejection_20261218.png
```

`collect` recomputes scores with the all-flavour model by default. The
historical Zbb-only Parquet used by the E4/E5 and toy commands is a different
input; do not overwrite it. To reproduce the projection without rebuilding the
cache, pass `inputs.cands` from `docs/data/gg_sm_reach_20261212.json` to
`analyze`; the Parquet sidecar supplies the model and event denominators.

### Presentation and website only

```bash
myenv/bin/python studies/calo_designs/gg_b0_feasibility.py
bash presentations/b0_gammagamma_flavour_20261212/build.sh
bash presentations/b0_gammagamma_feasibility_20261211/build.sh
python3 tools/radiative_site/build_site.py
```

The first command reads frozen JSON and writes figures/derived presentation
JSON only. The site build publishes 15 pages and 58 assets to
`/eos/user/r/rquaglia/www/workshare/bmumugamma_fccee`; the verified build has
no missing local references and publishes the deck under `slides/`.

Do not rerun production, reconstruction, BDT training, veto measurement, reach
fits or `config/studies/lbgamma_v5_production.yaml yields` merely to refresh a
figure or this README. Historical v1/v2/2026-12-05 assets remain under
`plots/calo/`; v3 assets remain under `plots/calov3/`.

## 9. Limitations that must travel with every number

1. Tight-cut MC statistics are small, especially 33 Zcc and 39 Zss at 0.99995;
   per-flavour slopes and the reach have unquantified MC-shape uncertainty.
2. Light-flavour veto efficiencies and BDT-cut factorisation are assumptions.
3. Frozen signal efficiency and B⁰ → π⁰π⁰ use the same production as BDT
   training. E4 removes B⁰/Bₛ signal sharing only; it is not independent
   background validation and leaves the π⁰π⁰ training contamination.
   Test-only signal shapes have reduced statistics, especially in the DSCB
   tails and the 45 restart-diagnosed fits.
4. E2 measures mass-only feed-down acceptance on one 1,000-event chunk per
   forced mode. It has no BDT-cut efficiency, veto, control-region
   normalization, full cutflow, non-Z, photon-misID, radiative or partially
   reconstructed model; its yields are not likelihood inputs.
5. Fake-Z shapes and BDT inputs are nominal Delphes for all designs.
6. No systematics, fit-model uncertainty, data-driven background normalisation,
   photon-misID scenario or exhaustive physical-background decomposition.
7. The **frozen** BDT is not an explicit b tag; light flavours dominate the
   measured Z background. §5.2.1 is a new named tag scenario with unchanged
   templates and no data/MC scale factor; its large gain is not part of the
   frozen baseline.
8. The 5σ Asimov benchmark alone is not a feasibility proof or a measurement
   proposal.
9. BG-1's truth class uses the immediate matched-photon parent; conversion
   ambiguity, two-b-hadron events and double counting across classes are not
   resolved. Its weighted class sum closes to the frozen inclusive Z yield,
   but it is not a fitted background model.

## 10. Extension programme (proposed, not frozen results)

The next stage must preserve the baseline above and write new named outputs.
The required work packages are:

### E1. Updated SM prediction and Bₛ time integration

- Re-read the current B⁰/Bₛ → γγ literature, including CP-averaged versus
  flavour-specific rates, helicity amplitudes and correlated theory errors.
- Add a versioned theory/production input with sourced \(N_Z\), Z branching
  fractions, \(f_d\), \(f_s\), \(\Gamma_s\), \(\Delta\Gamma_s\) and
  \(A_{\Delta\Gamma}\).
- Implement the production-time versus time-integrated Bₛ relation and test
  the limiting cases \(y_s\to0\) and full acceptance. Propagate a
  decay-time-dependent acceptance only if the simulation supports it.
- Acceptance: one documented normalization module used by both B⁰ and Bₛ, with
  closure tests and no overwrite of the 2026-12-10 JSON.

**Status 2026-12-11 (checkpoint, proposed not frozen):** implemented in
`gg_normalization.py` with `config/gg_b0_bs_theory_20261211.json`,
`docs/data/gg_normalization_scenarios_20261211.json` and 19 passing tests.
The frozen closure is exact. Remaining gate: PI accepts the sourced production
and tagged/untagged experimental convention; no replacement SM number is
claimed without a source.

### E2. Complete background normalization and peaking audit

- Enumerate B⁰/Bₛ → π⁰π⁰, π⁰η, ηη and radiative/partially reconstructed
  modes with branching fractions, limits and correlations. Keep measured
  values, assumptions and upper-limit scenarios distinct.
- Generate or reuse named samples; run the same observable candidate builder;
  attach truth afterwards. Measure each dominant background separately for
  the B⁰ and Bₛ windows and record the denominator of every efficiency.
- Include Z → qq̄, non-Z, photon-misID/conversion and merged-cluster scenarios.
  Normalize each component before fitting and identify control regions.
- Acceptance: a complete normalization table, per-component shapes and a
  baseline-versus-new cutflow; no forced-sample count presented as an
  inclusive physical yield.

**Status 2026-12-11 (checkpoint, not complete):** `gg_feeddown_audit.py`
implements the six branching chains, measured-versus-limit separation,
unique-event acceptance, Wilson/binomial errors and mass-only normalization;
12 tests pass. Remaining gates are BDT-selected feed-down efficiencies,
per-window shapes, control regions, baseline-versus-new cutflows, radiative
and partially reconstructed modes, and non-Z/photon-misID normalization.
Bₛ K*γ has only 84 × 1,000 Stage-1 events; Bₛ stage-0 chunks 77–92 failed.
No forced-sample yield is an inclusive physical Z → bb yield. The prepared
execution plan is in `docs/agents/GG_FEEDDOWN_BACKGROUND_PLAN.md`; the 1k
MVA pilot configuration is `config/studies/b2gammagamma_v5_mva_pilot.yaml`
(validated with the study driver, not executed).

**BG-1 status 2026-12-12 (complete decomposition, not a fit input):**
`gg_background_decomposition.py` truth-labelled all 1,116,215 inclusive
candidate-cache rows from the six 100k campaigns. The exact `(event, mass,
score)` join has zero missing rows, zero stale candidates and zero score/mass
difference; the per-flavour weighted sums close exactly to the frozen
Z→qq̄ expectation \(7.47983501\times10^9\). The dominant candidate class at
BDT > 0.4 is light-flavour combinatorial (87.0% of the expected yield),
followed by unmatched/mis-ID (4.6%), other (3.8%), charm combinatorial
(2.6%) and charm-neutral (1.9%). At BDT > 0.9999 light combinatorial is
73.3% and unmatched/mis-ID 24.4%. These are truth labels on inclusive
candidates, not new normalized samples, and the forced neutral feed-down
modes remain the separate E2 pilot.

### E3. Calorimeter response, systematics and mass resolution

- Validate the truth-level emulation against regenerated Delphes for the
  reference and named alternatives; retain closure tests on the same events.
- Vary energy scale, stochastic/constant/noise terms, angular resolution,
  threshold, merging distance, shower-shape and cluster-seed assumptions.
- Propagate photon energy/angular resolutions analytically into
  \(\sigma_{m_{\gamma\gamma}}/m_{\gamma\gamma}\), including the opening-angle
  term, then compare with the DSCB response and its non-Gaussian tails.
- Acceptance: named response scenarios, closure/linearity plots and a
  systematic covariance or nuisance model. A reweighted plot must not be
  presented as a regenerated Delphes sample when response enters reconstruction.

**Status 2026-12-12 (pilot, not frozen):** `gg_detector_response.py`
implements the analytic propagation and the same-chunk closure described in
§4, with 12 passing tests. It provides named analytic stress scenarios and the
nuisance interface, but no regenerated alternative sample. The DSCB tails are
statistics-limited and flagged. Remaining gate before a detector-systematics
model: a representative regenerated sample for at least one named alternative,
including merging/shower-shape/threshold response.

**Regenerated-IDEA closure checkpoint (Bₛ, before BDT and veto).** The
seed-78501 chunks give 175 exact original/upstream IDEA pairs out of 1,000
generated events per card. Pairing uses the ordered MC PDG, status, momentum,
mass and parent/daughter indices, not the seed or Stage 1 `event_entry`.
There are no exact pairs involving ALFA. Original and upstream IDEA retain
147/175 and 149/175 candidate events, respectively; 145/175 and 147/175 have
a truth-matched candidate. There are 143 common events with the same matched
Bₛ parent and a valid `idea_crystal` mass (67 Bₛ, 76 anti-Bₛ). These labels
are applied after candidate construction.

On those 143 candidates the mass half-width of the central 68% interval is
118.1 MeV (original), 37.8 MeV (`idea_crystal` v3 emulation) and 45.0 MeV
(upstream IDEA Delphes). The emulation-minus-regeneration width difference
is −7.2 MeV (paired event bootstrap 95% interval [−18.5, +2.2] MeV).
This subset supports the narrower response relative to the original card;
it does not establish a detector calibration, tail agreement, or a
comparison for ALFA. The overlapping events are not a random sample of the
full chunk. The regenerated stage changes the card and Delphes stack; the
emulation changes neither reconstruction nor the BDT.

Reproduce the audit from the historical chunks:

```bash
p=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee
s=outputs/studies/delphes_setups_gg
myenv/bin/python studies/calo_designs/gg_regenerated_closure.py \
  --original-stage0 "$p/bsmumugamma/outputs/studies/bs2gammagamma_v5_designs_100k/stage0/bs2gammagamma_phsp/chunks/bs2gammagamma_phsp_nev100000_chunk0_IDEA_edm4hep.root" \
  --original-stage1 "$p/calo_designs/studies/sig_v5_calo_v3_gg/stage1/bs2gammagamma/chunk_0.root" \
  --upstream-stage0 "$s/stage0/s3_new_idea/chunks/s3_new_idea_nev1000_chunk0_IDEA_edm4hep.root" \
  --upstream-stage1 "$s/stage1/s3_new_idea/chunk_0.root" \
  --alfa-stage0 "$s/stage0/s4_new_alfa/chunks/s4_new_alfa_nev1000_chunk0_IDEA_edm4hep.root" \
  --out docs/data/gg_regenerated_closure_20261211.json
```

The inputs are recorded in `config/studies/bs2gammagamma_v5_designs_100k.yaml`,
`config/studies/sig_v5_calo_v3_gg.yaml` and
`config/studies/delphes_setups_gg.yaml`. The result records ROOT checksums and
the two Stage 1 joins are verified against both photons' stored four-vectors.
For a representative paired validation including ALFA, replay a common
generator record in each detector instead of relying on a common seed.

### E4. Independent selection and optional flavour-tag scenario

- Produce independent signal and background samples for BDT validation;
  retrain per design only as a named scenario.
- Measure any `gg_ft_B_other` or `gg_ft_B_associated` requirement on all four
  Z flavours, with signal efficiency, mistag and baseline-versus-tag cutflows.
- Acceptance: no truth input to observable selection, no shared
  train/evaluation signal events, and a documented working-point choice.

**Status 2026-12-11 (test-only checkpoint, not full E4):**
`gg_test_split_validation.py` implements exact generated-event split matching,
frozen-cache/stored-score closure, native-dtype DSCB shapes and all 11 designs
at 154 cut points; 16 tests pass. B⁰/Bₛ signal efficiency uses no training
events. `best` remains the only design above 5σ for B⁰ (test-only 5.939579).
Remaining gates are independent background validation, the frozen π⁰π⁰
contamination, retraining scenarios, and any all-flavour flavour-tag
selection; the frozen working points are unchanged.

### E5. Simultaneous B⁰/Bₛ likelihood with nuisances

- Fit B⁰ and Bₛ simultaneously, retaining their distinct DSCB templates,
  shared production normalization and correlated detector response.
- Add constrained Z-flavour yields, control-region terms, signal/background
  shape nuisances, the measured π⁰π⁰ rate uncertainty and the new peaking
  components. Keep the present fixed-π⁰π⁰ fit as the frozen comparison.
- Propagate theory and normalization uncertainties separately from statistical
  precision; use toys to check coverage, bias and discovery/limit conventions.
- Acceptance: baseline recovery of the frozen numbers with nuisances disabled,
  then a documented nuisance-enabled scenario with stability and convergence
  checks. Do not quote a nuisance-enabled 5σ result as the frozen baseline.

**Status 2026-12-12 (pilot, not frozen):** `gg_simultaneous_fit.py` recovers
the frozen closure for all 11 designs (71/71 metrics each, maximum relative
deviation \(3.5\times10^{-7}\)), then adds the six named nuisance groups.
The `best` veto scenario gives \(Z(B^0)=5.496\) and \(Z(B_s)=16.845\) after
nuisances, but this is not the frozen 5σ result. Remaining gates are control
regions, new peaking components, measured π⁰π⁰/feed-down shapes, a validated
response prior and a real coverage study. The 40-toy run is exploratory and
does not calibrate discovery or limits.

### PI decisions before a measurement proposal

1. Endorse or reject `pi0_0p2_eta_1p0`, including its light-flavour
   factorisation.
2. Require direct light-flavour veto and tight-cut background measurements
   before quoting a design reach.
3. Approve the theory/Bₛ-time-integration convention and the complete
   background list.
4. Require independent signal/BDT validation and a detector-systematics model.
5. Only then compare a simultaneous-fit result with the 5σ benchmark and the
   theory precision.

## 11. Claim boundary

| Established by the frozen baseline | Not established |
|---|---|
| Expected Asimov reach under the documented model | An observed signal or a measured branching fraction |
| Frozen 2026-12-12 all-flavour reference: every design exceeds 5σ for B⁰ with the named veto (nominal 6.199, CLD 5.563); without the veto nominal and CLD are limits (3.960 and 3.321) | That any real detector is guaranteed to reach 5σ, or that the veto works equally on light flavours |
| IDEA crystal and `best` remain above 5σ without the veto | A validated regenerated response, natural width or tail model |
| Residual background is Zbb-dominated; Zcc/Zss/Zud are retained and bounded | A complete radiative-B, non-Z or mis-ID background model |
| The all-flavour BF ratio reaches σ(rλ)/rλ = 4.8–11.3% with the external fd/fs term | A calibrated tag result or E5 nuisances on the new precision cut |
| Bₛ statistical precision can be below the present theory spread | A Bₛ production-time branching-fraction interpretation |
| Per-design DSCB widths and twin-peak separation drive the reach | A validated detector-systematics or data-driven normalization model |
| The frozen fit converges at the selected points | That tight-cut MC statistics and factorization are adequate for publication |
| E3 analytic propagation reproduces the same-chunk emulated width over 0.91–1.02 | A validated regenerated response, natural width or tail model |
| E5 exactly recovers the frozen closure and quantifies nuisance degradation | A calibrated nuisance-enabled 5σ or coverage result, or a complete background model |
| Profile-likelihood toy fits reproduce the frozen Asimov fit and show the expected pseudo-experiment spread | A toy-calibrated CL\(_s\)/coverage model, including E5 nuisances |

The current frozen reference is a detector/background sensitivity study. The
extension programme is what turns it into a defensible branching-fraction
measurement and theory-test proposal.