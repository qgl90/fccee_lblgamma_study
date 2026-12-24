# B+ -> l nu gamma: missing-mass strategy (2026-12-13)

## Decision

The preferred fit observable should be the **Z-constrained missing mass**, not
only the thrust-direction corrected mass. At the Z pole the initial
four-momentum is known, so

\[
p_{\rm miss}=p_Z-\sum_i p_i^{\rm vis},
\qquad
m_{\rm miss}^2=p_{\rm miss}^2
\]

is an event-level observable. If the tag-side B is fully reconstructed, the
only remaining invisible particle is the signal neutrino and \(m_{\rm miss}\)
peaks at the neutrino mass.

The important qualification is that the **current inclusive event-level
missing mass is not yet a resolution**. It includes tag-side neutrinos,
unreconstructed neutral energy and detector losses. A full tag or an explicit
tag-side B mass constraint is required before using it as the primary fit
observable.

## Current 10k evidence

Selection: same-hemisphere lepton+photon, both E*(gamma) roots above 1 GeV,
visible mass < 5 GeV, pi0 veto and isolation. The corrected-mass cut is
**removed** so that the missing-mass shape is not sculpted by the observable it
would replace. Signal is truth-filtered to direct same-B photons; backgrounds
are not truth-filtered. Values are unique-event counts, not yields.

| Sample | Base events | median \(m_{\rm miss}^2\) [GeV²] | 68% interval [GeV²] | median \(\sqrt{m_{\rm miss}^2}\) [GeV] |
|---|---:|---:|---:|---:|
| signal e | 85 | 17.68 | [-8.63, 325.69] | 4.20 |
| signal mu | 86 | 41.00 | [-2.50, 400.56] | 6.39 |
| Zbb | 298 | 14.72 | [-2.91, 169.59] | 3.84 |
| Zcc | 79 | 4.53 | [-9.61, 56.74] | 2.13 |
| Zss | 4 | 0.11 | [-0.44, 3.58] | 0.37 |
| Zud | 4 | 9.17 | [-0.23, 20.10] | 2.15 |
| Ztautau | 66 | 1823.38 | [458.42, 3523.14] | 42.70 |

The opposite-side tag gives the same qualitative result: signal e/mu have 98/95
base events with medians 20.5/23.5 GeV², Zbb 289 events with median 9.1 GeV²,
and Ztautau 69 events with median 1826 GeV².

The signal and Zbb distributions overlap in the bulk. Ztautau is strongly
separated by its large missing mass, and Zcc is somewhat softer, but the
dominant Zbb background is not rejected by a narrow missing-mass peak. This is
expected: the tag-side B is not fully reconstructed, so its neutrals enter the
event missing four-momentum.

The current missing mass therefore has two possible roles:

1. a **shape/template variable** in the inclusive fit, which can still separate
   Zbb from Ztautau/Zcc;
2. a **precision observable** only after a tag-side B constraint.

It should not be described as a neutrino-mass resolution until the tag side is
complete.

## What "exploit Z" should mean operationally

### A. Fully tagged missing mass

Reconstruct the opposite B in a hadronic final state, then use

\[
p_{\rm miss}=p_Z-p_{B_{\rm tag}}-p_\ell-p_\gamma,
\qquad
m_{B_{\rm tag}}\simeq m_B.
\]

If the tag is fully hadronic, the missing four-momentum is the signal neutrino
and the distribution is a genuine resolution. The tag also fixes the signal
hemisphere, removing the lower-energy-hemisphere ambiguity.

The current 1k FEI-like pilot gives 0.3-0.9% truth-matched tag efficiency per
B-, with a 95% upper bound of 1.8-2.3%. The ideal sum of the four clean tag
modes is 3.3% (5.4% including the two a1 modes), before detector efficiency.
A 10% tag fraction is not supported. A high-statistics FEI with a broader tag
menu, vertexing and a tag BDT is a prerequisite, not a small correction.

### B. Inclusive event missing mass with templates

Without a complete tag, keep

\[
m_{\rm miss}^2=(\sqrt{s}-\sum E_{\rm vis})^2-\left|\sum \vec p_{\rm vis}\right|^2
\]

as a fit or BDT variable and use templates for:

- Zbb with tag-side hadronic/semileptonic composition;
- Zcc, Zss, Zud;
- Ztautau;
- exclusive semileptonic and radiative backgrounds;
- photon/neutral losses and conversions.

This can improve the fit even without a narrow peak, but it must be compared
with the frozen corrected-mass fit on the same events. The missing-mass shape
must not be selected or tuned using truth.

### C. Kinematic fit

For high-purity tags, impose the Z mass, the tag B mass and \(m_\nu\simeq0\),
and fit the remaining neutrino four-momentum. Report the fit probability,
pull distributions and the fraction of events with a valid solution. Do not use
this as a selection before measuring its efficiency on signal and backgrounds.

## Background implications

- **Ztautau** is the clearest missing-mass separation, but its expected loose
  rate is not zero and must be normalized.
- **Zbb** remains the dominant background; a missing-mass cut alone does not
  remove it.
- **Zcc** is softer in missing mass but has a larger production rate than Zss.
- **Zss/Zud** have few loose events in the current pilot; their 95% upper
  bounds, not zero, must enter the fit.
- Converted photons and neutral losses shift events into the missing-mass tail;
  the current neutral-cluster-only reconstruction does not model that
  resolution.

## Proposed next steps

1. **P1 missing-mass branch:** add the Z-constrained \(m_{\rm miss}^2\) as the
   primary fit variable in a parallel fit, keeping the corrected-mass result as
   the reference.
2. **P1 tag-side constraint:** implement one fully hadronic tag and measure
   \(m_{B_{\rm tag}}\), tag efficiency and missing-mass resolution on signal
   and Zbb.
3. **P2 fit comparison:** compare corrected-mass, inclusive missing mass and
   tagged missing mass on the same events, with the same background
   normalization and finite-MC treatment.
4. **P2 acceptance:** only make missing mass the frozen baseline if it improves
   the expected precision after background normalization, not because the
   distribution looks sharper in a truth-matched subset.
5. **P3 systematics:** add conversion/neutral-loss, tag-efficiency and
   background-shape uncertainties.

## Reproduction

```bash
python3 studies/bplus_lnugamma/missing_mass_pilot.py \
  --sample signal_e=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/signal_e \
  --sample signal_mu=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/signal_mu \
  --sample zbb=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zbb \
  --sample zcc=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zcc \
  --sample zss=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zss \
  --sample zud=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zud \
  --sample ztautau=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/ztautau \
  --direct signal_e --direct signal_mu \
  --tag same \
  --out outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/missing_mass_same_10k.json
```

The opposite-tag variant is the same command with `--tag opposite`.

Outputs:

- `outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/missing_mass_same_10k.json`
- `outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/missing_mass_opposite_10k.json`

## Caveats

- 10k events per background flavour; signal has 500 forced events per lepton.
- No tag-B reconstruction and no background normalization in this diagnostic.
- The corrected-mass cut is removed here; this is a shape study, not a
  replacement for the frozen fit.
- The missing mass uses the nominal \(\sqrt{s}\) and all reconstructed visible
  particles; ISR, beam-energy spread and detector acceptance are not unfolded.
- The sample has no converted-photon recovery; neutral losses enter the
  missing-mass tails.

## Checks

- `py_compile` clean for `missing_mass_pilot.py`.
- The same-tag and opposite-tag diagnostics ran successfully on all seven
  samples.
- JSON output is valid and records `base_events`, quantiles and fractions.
