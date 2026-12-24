# B+ -> l nu gamma: high-stat exclusive backgrounds and combined fit (2026-12-13)

> **Correction, 2026-12-24:** the exclusive backgrounds were selected harder than the central sample. Corrected rate errors: 3.17% (e) and 2.28% (μ) with fixed templates (was 2.68% and 2.20%), 115% and 88% with finite simulation (`docs/data/bplus_lnugamma_combined_fit_20261224.json`). See `docs/CODE_REVIEW_FIXES_2026-12-24.md`.

## Question

Do the high-score D0/D*0 tails and the pi0/eta exclusive semileptonic
backgrounds change the charged-channel sensitivity when included in a
simultaneous fit?

## Inputs and exact comparison

- High-stat forced samples: 50k pi0 l nu and 50k eta l nu; 100k D0 l nu and
  100k D*0 l nu. IDEA card, frozen 500 MeV veto and `corrected_mass500_v4`
  charged BDT.
- Templates use the native 14 corrected-mass x 9 BDT-score bins, per selected
  lepton flavour and pass/neutral-tag region.
- The fit uses the full 4360-file, 436M-event Z->bb central sample.
- Expected yields: N(B+) = 2 N_Z B(Z->bb) f_u = 7.2x10^11, PDG
  lepton-summed BF, forced e/mu 1:1 proposal. This is a named equal-flavour
  normalisation scenario, not an e/mu measurement.
- Zbb shapes and counts are free; pi0/eta have measured high-stat shapes and
  Gaussian normalisation constraints of 10%/15%; D0 has its measured 100k
  shape and a 50% constraint. D*0 has zero tight events and is kept as an
  upper bound, not inserted with an invented template.

## High-stat tight-band yields

| Mode | Tight counts / generated | Expected tight yield | 95% upper |
|---|---:|---:|---:|
| pi0 l nu | 116 / 50,000 | 1.30e5 | 1.52e5 |
| eta l nu | 56 / 50,000 | 2.82e4 | 3.53e4 |
| D0 l nu | 5 / 100,000 | 7.96e5 | 1.67e6 |
| D*0 l nu | 0 / 100,000 | 0 | 1.19e6 |

The 1k pilot overestimated pi0/eta by a statistical fluctuation; the
high-stat values are the ones to use. D0 is not negligible at the level of
the Zbb background. D0 and D*0 are not summed because of D*0 -> D0 feed-down.

## Simultaneous Asimov fit

Native 14x9 bins, 339 populated bins with central MC:

| Components | sigma(mu_e), fixed MC | sigma(mu_mu), fixed MC | sigma(mu_e), finite Zbb MC | sigma(mu_mu), finite Zbb MC |
|---|---:|---:|---:|---:|
| Zbb only | 2.47% | 1.91% | 112% | 85% |
| Zbb + pi0/eta + D0 | 2.68% | 2.20% | 113% | 87% |

The fixed-MC degradation is about 8-15% relative; the finite-Zbb-MC variant is
dominated by the central template statistics and is nearly unchanged. The
numerical injection closure has a maximum parameter deviation of 0.54% at the
non-unity injected point.

This native-bin result is **not** the frozen 62-bin result (3.3%/2.7%). It is
a named combined-background scenario, not a replacement. No observed data are
used.

## Limitations

- The D0 tight-band shape is carried by only 5 events; its 50% normalisation
  constraint is conservative but the shape is not yet data-controlled.
- D*0 has no tight-event shape; 1.19e6 is a one-sided upper bound.
- tau nu, nonresonant pi+ pi- l nu, D** and inclusive charmless semileptonic
  remain ungenerated.
- No detector systematics, reconstructed tag scale factor, angular or
  differential information is included.
- The fit is binned; an unbinned/KDE closure is not yet the baseline.

## Next step

1. Higher-stat D*0 and D0 in the tight band, or a data-driven D0/D*0 control.
2. Reconstructed 500 MeV tag acceptance and detector systematics.
3. Unbinned closure and the differential/global LCDA fit.

## Reproduction

```bash
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python scripts/fccstudy.py \
  config/studies/bplus_lnugamma_exclusive_background_highstat.yaml stage0 local -j 12
# central_loose.py on each chunk, then:
myenv/bin/python studies/bplus_lnugamma/exclusive_background_templates.py
myenv/bin/python studies/bplus_lnugamma/exclusive_highstat_summary.py
myenv/bin/python studies/bplus_lnugamma/fit_charged_with_exclusive.py
```

Frozen outputs:
`docs/data/bplus_lnugamma_exclusive_highstat_20261213.json`,
`docs/data/bplus_lnugamma_exclusive_highstat_templates_20261213.json`,
`docs/data/bplus_lnugamma_combined_fit_20261213.json`.
