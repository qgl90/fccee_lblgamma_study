# B+ -> l+ nu gamma: strategy comparison (2026-12-13)

## Question

Does the proposed inclusive/semi-inclusive FCC-ee strategy require changes to
the current charged-channel analysis, or is the frozen chain already equivalent?

## Verdict

The proposal is **directionally consistent** with the current inclusive route,
but it is **not equivalent** to the frozen selection. The largest differences
are:

1. the proposed tag is the **opposite hemisphere**; the frozen selection
   requires a b-jet/displacement proxy in the **signal hemisphere**;
2. the proposed fit observable is \(m_{\rm miss}^2\) built from an estimated
   signal-B momentum; the frozen fit uses the thrust-direction corrected mass
   \(m_{\rm corr}\);
3. the proposal explicitly requires Z->cc, Z->ss, Z->ud and Z->tau tau
   backgrounds; the documented B+ fit is Zbb-only;
4. the proposal chooses the **lower-energy hemisphere** as the signal
   hemisphere; the frozen selection does not apply that ordering.

The exclusive hadronic tag is not the baseline. The 1k FEI-like pilot measured
0.3-0.9% truth-matched tag efficiency per true B-, consistent with the
proposal's O(0.1-1%) exclusive-tag expectation. It is a cross-check, not a
replacement for the inclusive selection.

## What the current chain already implements

| Proposal element | Current implementation |
|---|---|
| Thrust axis and hemispheres | `central_loose.thrust_axis`; same thrust definition as FCCAnalyses |
| Same-hemisphere lepton + photon | `pass_same_hemi` |
| B-jet / displaced-track information | `n_disp_hemi`, `n_disp_other`, `b_proxy_score`; track d0 significance |
| Missing energy and momentum | `e_miss`, `m_miss2_event`, `e_miss_hemi`, `p_miss_axis_hemi` |
| B-mass constrained reconstruction | `m_corr` and the two massless-neutrino solutions from `kinematics.py` |
| Photon/lepton isolation and pi0 veto | `pass_iso`, `pass_pi0veto`, 500 MeV neutral veto |
| BDT | XGBoost on lepton, photon, isolation, m_vis, m_corr, Egamma*, missing energy, displacement counts |
| Inclusive Zbb fit and control regions | 4,360 central Zbb files, pass and neutral-tag regions |
| Exclusive tag cross-check | 1k FEI-like pilot, truth-matched tags only |

The current BDT features are exactly:

`lepton_p`, `lepton_iso_charged`, `lepton_iso_neutral`, `photon_e`,
`photon_dr_lepton`, `photon_mgg_pi0_distance`, `m_vis`, `m_corr`,
`hybrid_n_roots`, `e_gamma_star_min`, `e_gamma_star_max`, `e_miss_hemi`,
`m_miss2_event`, `n_disp_hemi`, `n_disp_other`.

## Differences and their status

### 1. Tag side: same-hemisphere b-jet proxy versus opposite tag

The frozen candidate cut is

```text
pass_b_proxy = (n_disp_hemi >= 1)
```

i.e. displaced tracks in the **same thrust hemisphere** as the lepton and
photon. This is a b-jet/displacement environment requirement, not an explicit
opposite-side B tag. The proposal uses the opposite hemisphere as the tag and
uses the signal side only for the lepton, photon and missing momentum.

A diagnostic on the same pilot events, with every other frozen cut applied:

| Definition | signal e | signal mu | Zbb pilot |
|---|---:|---:|---:|
| same-side b proxy, current | 103 | 102 | 29 |
| opposite-side b proxy (`n_disp_other >= 1`) | 112 | 109 | 28 |

These are event counts from 500 forced signal events and one 1k Zbb pilot,
**not physical yields**. The two definitions are nearly equivalent for Zbb,
but the comparison is not decisive: the reason to add the opposite tag is
Zcc/Zss/Zud rejection, which this Zbb-only test cannot measure.

### 2. Fit variable: m_corr versus m_miss^2

The proposal defines

\[
m_{\rm miss}^2 = (p_{B_{\rm sig}}^{\rm est} - p_\ell - p_\gamma)^2
\]

with \(p_{B_{\rm sig}}^{\rm est}\) estimated from the opposite hemisphere,
fragmentation and the Z momentum balance.

The frozen analysis instead uses the unsigned corrected mass from the thrust
direction plus the B-mass and massless-neutrino constraints. It stores the
event-level \(m_{\rm miss}^2\) only as a BDT input; it does not use it as the
fit variable. The proposal's B-momentum estimator is therefore **not
implemented**.

This should be tested as a separate reconstruction variant, not substituted
blindly. The thrust plus B-mass constraint already provides a peak near the B
mass; an external \(p_B\) estimate can add resolution tails and a bias if the
opposite hemisphere is not fully reconstructed.

The direct 10k full-event missing-mass diagnostic is in
`docs/BPLUS_LNUGAMMA_MISSING_MASS_STRATEGY_2026-12-13.md`. With the
corrected-mass cut removed, signal and Zbb overlap in \(m_{\rm miss}^2\), while
Ztautau separates strongly. The reason is that the tag-side B is not fully
reconstructed; a missing-mass *resolution* requires a tag-side B constraint,
not only the event-level visible four-momentum.

### 3. Lower-energy hemisphere

The proposal selects the hemisphere with the lower total reconstructed energy.
The frozen chain does not impose this ordering. It stores
`e_miss_hemi = sqrt(s)/2 - e_hemi`, which the BDT can use, but there is no
`e_sig < e_other` cut and no explicit energy-asymmetry feature.

On selected candidates in the pilot:

| Sample | selected candidates | fraction with signal side lower energy | median (E_sig-E_opp)/(E_sig+E_opp) |
|---|---:|---:|---:|
| signal e | 111 | 77.5% | -0.106 |
| signal mu | 110 | 80.0% | -0.101 |
| Zbb pilot | 36 | 61.1% | -0.034 |

This is a real but modest separation. It is suitable for a BDT feature or a
named cut variant; it is not yet a justified replacement for the current
hemisphere assignment.

### 4. Missing backgrounds

The documented B+ fit uses the inclusive Zbb central sample. The proposal
requires:

- Z->bb;
- Z->cc;
- Z->ss;
- Z->ud;
- Z->tau tau;
- the exclusive semileptonic and radiative feed-downs.

The current B+ configurations do not contain a Ztautau sample, and the
documented combined fit is Zbb-only. The existing background notes already list
B+->tau nu, nonresonant pi+ pi- l nu, D** and inclusive charmless
semileptonic as missing. These are not optional refinements: they must be
measured before quoting a final reach, especially because tau and light-flavour
events can fake real missing energy and displaced tracks.

The available Zbb-only comparison cannot establish how much the opposite-side
tag would reject Zcc/Zss/Zud. That needs the actual flavour samples.

### 5. BDT and full-event interpretation

The proposal lists energy asymmetry, per-hemisphere track multiplicities,
tag-side kinematics, and vertex information. The current BDT has displacement
counts and missing energy, but not:

- the tag-side visible momentum or estimated B momentum;
- the hemisphere energy asymmetry;
- per-hemisphere charged/neutral multiplicities;
- reconstructed secondary vertices (the EDM4hep input has no vertex
  collection; only track d0 significance is used).

Adding those variables is meaningful only after the opposite-tag and non-Zbb
samples are in place, otherwise the BDT will learn the Zbb-only composition.

## What should be done, in order

### P0: complete the background sample set

Add Z->cc, Z->ss, Z->ud and Z->tau tau to the same `central_loose` and BDT
pipeline. Report their selected counts, mass shapes and missing-energy
distributions before changing the selection. The existing B+ background
inventory already flags the missing exclusive modes; keep those separate.

### P0: compare the two tag definitions on all flavours

Add an explicit opposite-side branch using `n_disp_other`, and compare:

- same-side proxy (frozen);
- opposite-side tag (proposal);
- both.

Use signal, Zbb, Zcc, Zss, Zud and Ztautau on the same events. The deciding
quantity is background rejection at fixed signal efficiency, not the Zbb-only
event count.

### P1: test m_miss^2 with an explicit p_B estimate

Implement one transparent estimator from the opposite hemisphere, for example
the opposite visible momentum with a named fragmentation/energy-balance
correction. Compare its \(m_{\rm miss}^2\) resolution and fit precision with
the current \(m_{\rm corr}\). Keep the estimator and its failure modes visible;
do not use truth.

### P1: test the lower-energy-hemisphere cut

Add `e_sig < e_other` as a named cut variant and as a BDT feature. Current
pilot separation is 77-80% signal versus 61% Zbb; the final decision needs the
non-Zbb samples and the fit.

### P2: retrain the BDT with the selected additions

Only after P0-P1, add tag-side and energy-asymmetry variables, retrain with
event-level folds, and check mass sculpting, closure and stability. Do not
combine the BDT training with truth labels.

### P2: keep the exclusive tag as a cross-check

The 1k FEI pilot gives 0.3-0.9% truth-matched efficiency per B-, consistent
with the proposal's exclusive-tag range. It does not support a 10% assumption
and should not become the primary strategy.

## Reference check

The cited reference is real: arXiv:2508.04471, published as
JHEP 04 (2026) 011, "Prospects of searches for invisible B-meson decays at
FCC-ee". It is an invisible/semi-invisible B study; the B+->l nu gamma
adaptation in the proposal is a strategy extrapolation, not an existing
published B+->l nu gamma result. The FCC-ee exclusive-tagging reference,
Eur. Phys. J. C 85 (2025) 893, is also a tagging study; it does not by itself
validate this channel's background model.

## Bottom line

The current chain is a valid inclusive starting point and already contains
most of the proposal's reconstruction ingredients. It is **not yet the
proposal's analysis** because the tag side, the fit observable and the
non-Zbb/tau background set differ. The largest physics risk is not the BDT
choice; it is quoting a reach from a Zbb-only fit while the proposed strategy
explicitly relies on rejecting Zcc, Zss, Zud and Ztautau.

## Provenance

- Current selection: `studies/bplus_lnugamma/central_loose.py`.
- Current BDT: `studies/bplus_lnugamma/charged_bdt_pilot.py`.
- Current fit: `docs/BPLUS_LNUGAMMA_FIT_2026-12-13.md`.
- Current background inventory: `docs/BPLUS_LNUGAMMA_EXCLUSIVE_BACKGROUND_2026-12-13.md`.
- FEI pilot: `docs/BPLUS_LNUGAMMA_FEI_TAG_PILOT_2026-12-13.md`.
- Diagnostic event samples: `outputs/studies/bplus_lnugamma/loose_forced_comparison_v2_symmetric_veto/` and `outputs/studies/bplus_lnugamma/central_pilot/`.

This note is a design review, not a new frozen result.
