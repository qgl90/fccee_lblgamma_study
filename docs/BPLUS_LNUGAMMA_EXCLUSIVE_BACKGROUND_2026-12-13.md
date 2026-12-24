# B+ -> l+ nu gamma: exclusive semileptonic background inventory (2026-12-13)

## Question

Does the Z->bb-only charged fit miss exclusive B+ semileptonic backgrounds that
survive the frozen 500 MeV veto and charged BDT, and which modes need dedicated
high-statistics production before a final sensitivity statement?

## Exact comparison

- Six forced samples, 1,000 generated B+ decays each, from
  `config/studies/bplus_lnugamma_exclusive_background_1k.yaml`.
- Same IDEA Delphes card, `central_loose.py` candidate builder, frozen
  `corrected_mass500_v4` BDT and tight score 0.9869818.
- One best-scoring candidate per event; no mass cut beyond the tight band.
- Normalisation: N(B+) = 2 N_Z B(Z->bb f_u = 7.2x10^11, a PDG 2024
  lepton-summed BF, and the forced e/mu 1:1 proposal. This is an
  equal-flavour scenario, not an e/mu measurement.
- A zero selected count is converted to a one-sided 95% Poisson upper bound;
  it is not treated as a zero physical background.

## Observed result

| Mode | PDG BF | Tight pass / 1000 | Expected tight yield | 95% upper |
|---|---:|---:|---:|---:|
| pi0 l nu | 7.80e-5 | 11 | 6.18e5 | 1.02e6 |
| eta l nu | 3.5e-5 | 4 | 1.01e5 | 2.31e5 |
| rho0 l nu | 1.58e-4 | 0 | 0 | 3.41e5 |
| omega l nu | 1.19e-4 | 0 | 0 | 2.57e5 |
| D0 l nu | 2.21e-2 | 0 | 0 | 4.77e7 |
| D*0 l nu | 5.53e-2 | 0 | 0 | 1.19e8 |

The pi0/eta component is about 7% of the 1.0x10^7 Z->bb background in the
same band. It is not negligible relative to the present fit precision, but
11 and 4 selected events are not enough for a reliable shape constraint.
D0 and D*0 are not summed: D*0 -> D0 pi0/gamma feed-down overlaps the
exclusive D0 sample. Their zero counts only bound the high-score tail at
1k; dedicated high-statistics production is required.

## Limitations

- Forced samples are shape/efficiency probes, not physical yields by
  themselves; the e/mu 1:1 proposal is not the physical phase-space mixture.
- The 500 MeV veto is applied; no reconstructed tag scale factor or detector
  systematic is included.
- The missing channels are B+ -> tau+ nu, nonresonant pi+ pi- l+ nu, D**
  and D(*) pi l nu feed-down, and inclusive charmless semileptonic.
- The current combined fit does not include these components. Adding the
  measured pi0/eta yields with an assumed shape would understate the shape
  uncertainty.

## Next step

1. High-statistics D0/D*0 production (and D** feed-down) with truth-based
   overlap subtraction.
2. A simultaneous template fit with pi0/eta, Z->bb and the neutral-tag
   control, including the finite-MC nuisance.
3. Reconstructed 500 MeV tag acceptance and detector systematics.

## Reproduction

```bash
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python scripts/fccstudy.py \
  config/studies/bplus_lnugamma_exclusive_background_1k.yaml stage0 local -j 6
# central_loose.py on each stage0 file, then:
myenv/bin/python studies/bplus_lnugamma/exclusive_background_yield.py
```

Frozen summary: `docs/data/bplus_lnugamma_exclusive_background_1k_20261213.json`.
Figure: `docs/data/bplus_lnugamma_exclusive_background_scores_20261213.png`.
