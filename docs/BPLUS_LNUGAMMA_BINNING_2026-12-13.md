# B+ -> l+ nu gamma: binning stability and unbinned cross-check (2026-12-13)

## Question

Is the binned charged-channel fit stable under rebinning, and does an unbinned
extended KDE likelihood agree with it on a reduced event-level sample?

## Sample and split

Source: `outputs/studies/bplus_lnugamma/corrected_mass500_v4/mass_template_pilot/candidate_templates.csv`.

Selection: `3 < m_corr < 7 GeV`, BDT > 0.90, `signal_fiducial_direct` versus
`central`.  This gives 650 candidates: 309 signal and 341 central Zbb.

A deterministic stratified half-split gives:

- template A: 154 signal, 170 background;
- pseudo-data B: 155 signal, 171 background;
- reduced signal fraction 47.55%.

This is a high-purity estimator closure, not the physical Zbb S/B or a data
measurement.

## Binned result

The fit is a two-dimensional Poisson template fit in corrected mass and BDT.
Signal fraction `f` is the parameter; total normalization is fixed and the
background shape is the A-half template.

| Scheme | mass x BDT bins | total bins | f | sigma(f) | bias |
|---|---|---:|---:|---:|---:|
| mass4_score2 | 4x2 | 8 | 41.05% | 5.06% | -6.49 pp |
| mass6_score3 | 6x3 | 18 | 45.30% | 4.76% | -2.25 pp |
| mass8_score4 | 8x4 | 32 | 43.92% | 4.51% | -3.62 pp |
| mass10_score3 | 10x3 | 30 | 45.25% | 4.48% | -2.29 pp |
| mass10_score5 | 10x5 | 50 | 44.69% | 4.09% | -2.85 pp |

The supported 2D schemes span 4.24 percentage points. Coarse bins are biased
low; the finest supported 50-bin fit has -2.85 pp bias.

The frozen native 14x9 binning and the finer schemes are **unsupported** on
this half-split: pseudo-data occur in bins with zero template support.  This is
a reduced-sample statement, not a failure of the full 339-bin central fit.

## Unbinned result

A two-dimensional Gaussian KDE is built on A and fitted to B with an unbinned
likelihood:

`L(f) = prod [(1-f) b(x_i) + f s(x_i)]`.

| Quantity | Value |
|---|---:|
| f | 47.14% |
| sigma(f), Fisher | 6.22% |
| bias vs 47.55% | -0.41 pp |
| difference from finest binned | +2.44 pp |

The KDE is less precise than the binned Fisher estimate on 326 events, but it
is closer to the pseudo-data truth.

Bandwidth scan (multipliers of Scott's factor): 0.7->45.47%, 0.85->46.32%,
1.0->47.14%, 1.2->48.37%, 1.5->50.58%, 2.0->54.96%.  The 0.7-1.2 band spans
2.9 pp; 2x Scott shifts +7.4 pp.

## Negative control

A six-bin mass-only projection gives 65.24% +/- 11.75% (bias +17.70 pp).  Mass
alone does not separate the two components; the BDT dimension is necessary.

## Verdict

- The binned estimator is consistent with the unbinned result within the
  reduced-sample precision.
- Coarse 2D bins show a real negative bias; binning is not declared stable at
  the sub-percent level.
- The native 14x9 binning cannot be validated with this half-split; a larger,
  statistically independent event-level sample is required.
- The full frozen fit uses 339 populated bins from the complete central sample
  and is not replaced by this closure.

## Reproduction

```bash
myenv/bin/python studies/bplus_lnugamma/fit_binning_stability.py
myenv/bin/python -m pytest studies/bplus_lnugamma/test_fit_binning_stability.py -q
```

Outputs:
`docs/data/bplus_lnugamma_binning_unbinned_20261213.json`,
`docs/data/bplus_lnugamma_binning_unbinned_20261213.png`.

Web page:
`https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/bplus_lnugamma.html#binning-stability`.
