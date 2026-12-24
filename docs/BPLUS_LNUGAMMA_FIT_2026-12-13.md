# B+ -> l+ nu gamma: full inclusive Zbb rate fit (2026-12-13)

## Question

What local electron and muon signal-rate precision follows from the complete usable
Winter2023 IDEA Z->bb sample, with the frozen 500 MeV neutral veto and charged BDT,
and how well does the neutral-tag sample constrain the background?

## Inputs and denominators

- 4,360 verified `p8_ee_Zbb_ecm91` files, 436,000,000 events, 206,335,779 top candidates.
- 4,382 planned files. Twenty-two failed files lack the required `podio_metadata`
  collection and are excluded; no file is pending.
- 62 fit bins: two lepton flavours, pass/neutral-tag regions, coarse corrected-mass
  and BDT-score bins.
- Signal templates: the frozen `sig_v5_calo_v3`-era B+ -> l nu gamma phase-space
  sample reweighted to the finite-mass single-photon model.
- Tight band: corrected mass 4.8-5.6 GeV and BDT >= 0.9869818.

The 22 exclusions are inspection-verified: their ROOT files contain only an
`events` tree and no EDM4hep metadata. They are not counted as zero background.

## Method

The fit is an Asimov rate-only fit with eight parameters: electron and muon signal
strengths, and three central-background scales per lepton flavour, shared across
the veto regions and bins. Two covariance variants are reported:

- `fixed_mc`: background shapes and normalisations are exact.
- `finite_central_mc`: the total background in each bin is profiled with its
  auxiliary MC count; component fractions are held fixed.

The SM Asimov point is analytic: the likelihood is flat to about 1e-21 there, so
the expected covariance is returned directly. Non-unity injection closure still
uses the numerical solver and closes to <= 4.2e-9 in every parameter.

## Results

| Channel | Tight-band signal | Total background | S/(S+B) |
|---|---:|---:|---:|
| Electron | 60,158 | 10.239M | 0.584% |
| Muon | 85,019 | 10.336M | 0.816% |

Same-B neutral mesons are 84% of the electron pass background and 89% of the
neutral-tag control. The neutral-tag sample has no selected signal MC; its total
background is 5.3% (electron) and 5.2% (muon) of the veto-pass sample. It is a
mixed pure-background control, not a signal-shape constraint.

| Variant | sigma(mu_e) | sigma(mu_mu) |
|---|---:|---:|
| Fixed MC | 3.26% | 2.67% |
| Finite MC | 148% | 121% |

The finite-MC numbers are dominated by the available Zbb statistics in the
sub-percent signal region. They are local expected errors at the benchmark, not
confidence intervals or a branching-fraction measurement. Non-Zbb backgrounds,
outside-fiducial feed-in, detector systematics, angular information and calibrated
background-shape constraints are not included.

## Reproduce

```bash
myenv/bin/python studies/bplus_lnugamma/merge_charged_inclusive.py \
  work/condor_tasks/bplus_lnugamma_inclusive_v1/full \
  --out outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/central.json \
  --unusable outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/unusable.json
myenv/bin/python studies/bplus_lnugamma/fit_charged_rates.py \
  outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json \
  outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/central.json \
  --out outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/first_rate_fit.json
myenv/bin/python studies/bplus_lnugamma/charged_control_regions.py \
  outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json \
  outputs/studies/bplus_lnugamma/corrected_mass500_v4/final_fit_4360_20261213/central.json \
  --out docs/data/bplus_lnugamma_control_regions_4360_20261213.json
```

Frozen summary: `docs/data/bplus_lnugamma_final_fit_4360_20261213.json`.
Web page: `https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/bplus_lnugamma.html#interim-fit`.

## Next steps

1. WP3: produce the remaining dedicated semileptonic and radiative backgrounds at
   sufficient statistics and add their normalisations to the fit.
2. WP6: fold the named calorimeter designs into the reconstructed 500 MeV tag
   acceptance; the present scan is truth-level.
3. WP8/WP9: build detector-folded mass/angular templates and the joint LCDA fit.
