# B+ -> l+ nu gamma: larger event-level closure, toy fit and freeze decision (2026-12-13)

> **Correction, 2026-12-24:** the exclusive backgrounds were selected harder than the central sample. Corrected rate errors: 3.17% (e) and 2.28% (μ) with fixed templates (was 2.68% and 2.20%), 115% and 88% with finite simulation (`docs/data/bplus_lnugamma_combined_fit_20261224.json`). The toy fit had three faults; with them fixed the pull widths are 1.00 and 0.99, not 0.40 and 0.35. See `docs/CODE_REVIEW_FIXES_2026-12-24.md`.

## Question

The first binning closure used 326 selected events and could not populate the
native 14x9 grid.  A statistically independent event-level sample was processed
to answer three questions:

1. Is the binned estimator stable when the reduced sample is enlarged?
2. Does an unbinned KDE remain a defensible alternative?
3. What does a representative toy fit look like, and which fit should be frozen?

This is an estimator and expected-sensitivity study, not an observed result.

## Larger independent sample

- 16 new, disjoint Winter2023 IDEA `p8_ee_Zbb_ecm91` files.
- 5,000 events read from each; 80,000 new central events.
- 37,602 new top-ranked central candidates after the frozen ranking.
- The independent 603-event forced-signal sample is reused unchanged.
- All-BDT selection: `3 < m_corr < 7 GeV`, BDT >= 0.0: 16,970 candidates,
  354 signal and 16,616 central background.
- High-purity selection (BDT >= 0.90): 499 candidates, 309 signal and 190
  background; too few to populate the native grid.

The all-BDT sample is deliberately signal-enhanced (2.09% signal before the
half-split); it tests bin support and estimator stability, not the physical
Zbb S/B.

## Binning result

The supported schemes span a fitted fraction of 1.94-2.21%; the supported
spread is 0.69 percentage points.  The 20x9 scheme gives
`2.21% +/- 0.37%` (bias `+0.12 pp`).  The unbinned 2D KDE gives
`1.75% +/- 0.34%`, i.e. `-0.46 pp` from the finest binned result.  It is less
precise and bandwidth-sensitive.

The fixed native 14x9 scheme is **not supported by this reduced sample**: at
least one pseudo-data event falls in a cell with zero template support.  This
is a property of the half-split (8,485 pseudo-data events), not of the full
4,360-file central fit, which has 339 populated native bins.

## Representative toy fit

The toy is a Poisson draw from the frozen full-sample expected yields.  The
fit is the same 14-parameter likelihood as the combined fit: two signal
strengths, six Zbb background scales and six Gaussian-constrained exclusive
scales, in the native 14x9 mass x BDT grid and both lepton flavours.

Expected yields:

| Channel | Full signal | Full Zbb+exclusive | Tight-band signal | Tight-band background | Tight S/(S+B) |
|---|---:|---:|---:|---:|---:|
| e | 790,446 | 2.157e11 | 60,158 | 1.024e7 | 0.58% |
| mu | 797,268 | 2.112e11 | 85,019 | 1.034e7 | 0.82% |

The representative toy fit returns strength `0.988 +/- 0.040` (e) and
`0.991 +/- 0.033` (mu); fitted signal `780,966` and `789,949` against
`790,446` and `797,268` expected.  The 100-toy pull widths are 0.40 and 0.35
when using the MINUIT Hessian; these errors are conservative and are not used
as the final precision.

The frozen Asimov covariance gives 2.68% (e) and 2.20% (mu) with fixed
templates.  Allowing the finite Zbb MC to fluctuate gives 113% and 87%.  The
channel is therefore not a standalone discovery: S/(S+B) is below 1% in the
tight band.  A measurement at the 2-3% level requires a data-driven background
normalisation or a much larger controlled Zbb template.  No observed limit is
quoted.

## Freeze decision

**Freeze the binned Poisson likelihood in the native 14x9 corrected-mass x BDT
grid**, with the 14 parameters above.  Do not replace it with the unbinned
KDE and do not rebin to 20x9 for production.  The 20x9 and 4x2 schemes are
validation schemes; the native full-sample fit has 339 populated bins and is
the reference.

Evidence:

- full central sample: 4,360 verified files, 436 million events, 339 populated
  native bins;
- larger independent sample: 8 of 9 schemes supported; 0.69 pp supported
  spread; unbinned difference -0.46 pp;
- native 14x9 zero-support warning is confined to the reduced half-split;
- fixed-MC precision 2.68%/2.20%; finite-MC 113%/87%.

## Reproduction

```bash
# 16 new files, 5,000 events each, four workers
cat /tmp/bplus_larger_files.txt | while read -r f; do
  s=$(basename "$f" .root); mkdir -p /tmp/bplus_larger_bkg/$s
  env -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH myenv/bin/python \
    studies/bplus_lnugamma/central_loose.py --input "$f" --max-events 5000 \
    --out-dir /tmp/bplus_larger_bkg/$s --tag larger
done
myenv/bin/python studies/bplus_lnugamma/build_larger_candidate_sample.py \
  --root /tmp/bplus_larger_bkg \
  --model-dir outputs/studies/bplus_lnugamma/corrected_mass500_v4/model \
  --signal outputs/studies/bplus_lnugamma/corrected_mass500_v4/mass_template_pilot/candidate_templates.csv \
  --out outputs/studies/bplus_lnugamma/corrected_mass500_v4/larger_event_sample_20261213/candidates.csv
myenv/bin/python studies/bplus_lnugamma/fit_binning_stability.py \
  --candidates outputs/studies/bplus_lnugamma/corrected_mass500_v4/larger_event_sample_20261213/candidates.csv \
  --score-min 0 \
  --out docs/data/bplus_lnugamma_binning_larger_20261213.json \
  --figure docs/data/bplus_lnugamma_binning_larger_20261213.png
myenv/bin/python studies/bplus_lnugamma/toy_fit_charged.py \
  --out docs/data/bplus_lnugamma_toy_fit_20261213.json \
  --figure docs/data/bplus_lnugamma_toy_fit_20261213.png --toys 100
```

Inputs for the toy are the frozen full central, signal and exclusive template
JSONs listed in `docs/data/bplus_lnugamma_toy_fit_20261213.json`.

## Limitations

- The larger background sample is 80,000 input events, not the full 436
  million; native 14x9 support is only asserted from the full-sample fit.
- The toy fit uses MINUIT Hessian errors; pull widths below one show those
  errors are conservative.  The frozen Asimov covariance is the precision
  reference.
- Detector systematics, tag-transfer calibration, the angular fit and the
  data-driven background normalisation are not included.
- The signal model is the finite-mass, single-real-photon benchmark; no
  observed FCC-ee data are used.

## Web page

`https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/bplus_lnugamma.html#expected-toy`
and `#larger-sample-freeze`, `#fit-freeze`.
