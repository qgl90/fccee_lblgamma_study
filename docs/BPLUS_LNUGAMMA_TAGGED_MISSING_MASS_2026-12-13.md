# B+ -> l+ nu gamma: tagged missing-mass branch (2026-12-13)

## Question

Can a tag-side B candidate and a missing-mass observable replace the corrected
mass `m_corr` for the B+ -> l+ nu gamma feasibility fit?

This note records the branch requested after the inclusive missing-mass pilot.
It is a method study, not an observed measurement or a new branching-fraction
limit.

## Inputs

| Sample | Content |
|---|---|
| signal e | 10,000 forced `B+ -> e+ nu gamma` three-body PHSP decays, IDEA Delphes, seed 95601 |
| signal mu | 10,000 forced `B+ -> mu+ nu gamma`, IDEA Delphes, seed 95602 |
| background | 10,000 Winter2023 IDEA `p8_ee_Zbb_ecm91` events, `events_000083138.root` |

The forced signal fraction is 1.0 and the PHSP photon spectrum is not the
finite-mass form-factor prediction. These samples measure tag efficiency and
observable resolution only.

Generation config: `config/studies/bplus_lnugamma_phsp_tagstat.yaml`.
The `central_loose.py` candidate builder was extended with
`px_hemi0/1`, `py_hemi0/1`, `pz_hemi0/1` so the opposite-hemisphere four-vector
is available. The signal-side selection is unchanged.

## Tag definitions

1. **FEI-like partial tag** (`fei_tag_pilot.py` plus the new tag
   four-momentum): a hadronic B- candidate in
   `B- -> D0 pi-, D*0 pi-, D0 rho-, D*0 rho-`, opposite to the signal
   hemisphere and not sharing the signal lepton or photon.
2. **Opposite-hemisphere tag**: the four-vector sum of all reconstructed
   particles in the thrust hemisphere opposite to the signal lepton. This is
   complete by construction but is not a B-mass candidate.

The tagged missing four-momentum is

```
p_miss = (sqrt(s), 0, 0, 0) - p_tag - p_lepton - p_photon
```

with `sqrt(s) = 91.188 GeV`. The `m_B`-constrained variant replaces the tag
energy by `sqrt(|p_tag|^2 + m_B^2)`.

## Result 1: the present FEI tag is partial

On the 10k samples, the FEI best-candidate tag fraction is 73.8% (e) and 72.2%
(mu), but these are mostly wrong combinations. The truth-matched fraction is
only 0.14% (3 events) and 0.23% (5 events).

Even for those truth-matched candidates, the tag is a partial B
reconstruction: the electron `m_miss` median is 57.4 GeV and the muon median is
29.4 GeV (5 events). The tag candidate has a B-like mass (about 5.2 GeV) but
does not contain all B daughters, so subtracting it leaves the missing
tag-side activity in `p_miss`. The FEI-like tag therefore cannot support a
missing-mass fit without a full exclusive reconstruction.

## Result 2: the complete hemisphere tag is broad

`tagged_missing_mass.py --tag-mode hemisphere` retains 100% of the selected
candidates by construction. Base-selection numbers:

| Quantity | Signal e | Signal mu | Z -> bb |
|---|---:|---:|---:|
| selected candidates | 2,156 | 2,134 | 427 |
| `m_corr` median [GeV] | 4.40 | 4.39 | 3.77 |
| `m_corr` 68% half-width [GeV] | 0.72 | 0.69 | 1.35 |
| `m_miss` median [GeV] | 11.14 | 11.28 | 21.93 |
| `m_miss` 68% half-width [GeV] | 10.40 | 10.50 | 13.55 |

The corrected mass has the sharper signal. The hemisphere missing mass is
broad because the opposite hemisphere contains fragmentation and the signal
hemisphere itself is not fully exclusive.

## Result 3: same-event fit comparison

The frozen charged BDT (`outputs/studies/bplus_lnugamma/corrected_mass500_v4/model`)
is applied to the same events; the signal is restricted to direct truth
candidates. Both observables are fitted with a binned Poisson Asimov template,
the background normalisation is floated, and the signal-yield error is quoted.
These are **shape comparisons on the 10k samples**, not the frozen fit.

| Selection | Observable | e error | mu error | signal / Zbb events |
|---|---|---:|---:|---:|
| BDT > 0.9 | `m_corr` | 3.04% | 2.99% | 1,565 / 11 (e); 1,595 / 11 (mu) |
| BDT > 0.9 | `m_miss` (hemisphere) | 2.90% | 2.82% | 1,565 / 11 (e); 1,595 / 11 (mu) |
| no BDT | `m_corr` | 3.21% | 3.06% | 1,835 / 303 (e); 1,863 / 303 (mu) |
| no BDT | `m_miss` (hemisphere) | 3.48% | 3.44% | 1,835 / 303 (e); 1,863 / 303 (mu) |

The 10k Zbb sample has zero events at the frozen tight threshold
(0.9869818), so a tagged fit at that threshold is not statistically defined.
At the loose threshold the two observables are comparable; without a BDT the
tagged mass is worse (3.4-3.5% versus 3.1-3.2%). The frozen full-statistics corrected-mass fit gives
3.26% (e) and 2.67% (mu) with fixed MC shapes, and 148%/121% with finite Zbb
MC. The tagged branch does not improve on that result.

## Files

- `studies/bplus_lnugamma/tagged_missing_mass.py`: tag join and missing-mass builder.
- `studies/bplus_lnugamma/tagged_missing_mass_fit.py`: same-event template comparison.
- `studies/bplus_lnugamma/plot_tagged_missing_mass.py`: snapshot and figure.
- `studies/bplus_lnugamma/fei_tag_pilot.py`: now writes tag four-momenta and daughter indices.
- `docs/data/bplus_lnugamma_tagged_missing_mass_20261213.json`
- `docs/data/bplus_lnugamma_tagged_missing_mass_20261213.png`
- `outputs/studies/bplus_lnugamma/fei_tag_pilot_tagstat_10k/`
- `outputs/studies/bplus_lnugamma/central_loose_tagstat_10k/`
- `outputs/studies/bplus_lnugamma/tag_definition_pilot_10k_hemi/`
- `outputs/studies/bplus_lnugamma/tagged_missing_mass_tagstat_10k/`

## Limitations and next step

- Only Z -> bb background is used; Z -> cc/ss/ud, tau tau, exclusive
  semileptonic backgrounds and the neutral-veto transfer are not in this
  branch.
- The 10k Zbb sample is too small at the frozen BDT threshold.
- The hemisphere tag is not a B tag; the FEI candidate is partial and its
  truth-matched efficiency is O(0.2%).
- The only defensible next step is a full exclusive FEI reconstruction (all B
  daughters, no extra tag-side particles) or a much larger Zbb sample with the
  same tag. The current data do not support promoting the tagged missing mass
  over the corrected-mass fit.
