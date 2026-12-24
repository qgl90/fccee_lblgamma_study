# B+ -> l+ nu gamma: detector-folded differential feasibility (2026-12-13)

## Question

Can the photon rest-frame energy and photon-lepton angular spectra be unfolded
with the named ECAL designs, and does the detector response choose a design?

## Inputs and method

- 429 electron and 424 muon fiducial signal events, `E_gamma* > 1 GeV`.
- Event weights from the finite-mass NLL + power + higher-twist model
  (`reweight_finite_ht_e`, `reweight_finite_ht_mu`); the weights are applied
  event by event. This is the same model used by the frozen rate fit.
- The photon energy and direction are smeared with each named design. The
  photon energy is measured in the true B rest frame; the photon-lepton
  opening angle is also measured in that frame. The B frame is truth-level in
  this pilot.
- Bins: six `E_gamma*` bins from 1 to 3 GeV; four opening-angle bins between
  -1 and 1.
- 100 paired response toys per channel and design.
- Reference selected yields are the frozen tight-BDT regions:
  `60158.3` electron and `85018.8` muon events. The BDT acceptance is **not**
  folded differentially and no background is included.

## Results

| Design | e E* purity | e off-diag. | mu E* purity | mu off-diag. | e angle purity |
|---|---:|---:|---:|---:|---:|
| IDEA towers | 96.92% | 1.53% | 96.63% | 1.35% | 99.24% |
| IDEA crystal | 98.70% | 0.14% | 99.71% | 0.04% | 100.00% |
| CLD Si-W | 98.45% | 1.28% | 97.77% | 2.52% | 100.00% |
| ALLEGRO | 99.01% | 1.23% | 98.61% | 1.40% | 100.00% |
| GRAiNITA | 99.49% | 0.58% | 99.21% | 0.35% | 100.00% |
| idealised best | 99.60% | 0.48% | 99.71% | 0.04% | 100.00% |

Signal-only Asimov bin errors at the reference yields are about 1.3% per
electron bin and 1.0% per muon bin.

## Finding

- Energy migration is at the few-percent level. IDEA towers and CLD show
  the largest off-diagonal fraction; the idealised and crystal responses are
  the most diagonal.
- The angular response does not move events across 0.4-wide opening-angle
  bins in this proxy. An angular-shape measurement with this binning is not
  design-discriminating.
- Detector migration is not the limiting factor for the differential
  feasibility. The missing differential background, the non-folded BDT
  acceptance and the true B frame dominate the uncertainty of this pilot.
- Do not quote these bin errors as a measurement precision.

## Limits

- Signal only; no background subtraction or background template.
- True B rest frame; no reconstructed thrust-axis or neutrino solution.
- No differential BDT acceptance or unfolding.
- No photon reconstruction efficiency, shower merging or full per-design
  reconstruction.

## Next

Fold the inclusive and exclusive background templates into the same
`E_gamma*` and angular bins, then perform the simultaneous rate-plus-shape fit.
That is the WP9/WP10 step; this note is a feasibility benchmark.

## Reproduction

```bash
for ch in e mu; do
  myenv/bin/python studies/bplus_lnugamma/detector_differential.py \
    --kinematics outputs/studies/bplus_lnugamma_phsp_veto500_validation/truth/kinematics_table.csv \
    --weights outputs/studies/bplus_lnugamma_phsp_pilot_v2/reweight_finite_ht_${ch}/weights.csv \
    --reference outputs/studies/bplus_lnugamma/corrected_mass500_v4/first_pass_fit_signal_v2.json \
    --channel ${ch} --toys 100 --seed 20261213 \
    --out docs/data/bplus_lnugamma_differential_${ch}_20261213.json \
    --figure docs/data/bplus_lnugamma_differential_${ch}_20261213.png
done
```

Tests: `studies/bplus_lnugamma/test_detector_differential.py`.
