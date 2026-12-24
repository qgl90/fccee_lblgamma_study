# PI review 2: all four decay chains on the new calorimeter engine

2026-12-23. Status: **accepted by the PI**. Nothing published changes.

## Question

Do Λb→Λγ, B→K*γ, Bs→μμγ and B→γγ give the same physics when the whole event is emulated (v4) instead of only the candidate photon (v3)?

## Answer

**Yes, within the precision of 1,000 events per sample.**

- Without emulation, all outputs are identical to the frozen ones, and the published Λb yields reproduce (S = 328,223, FoM 490.59).
- With emulation, matched-event counts differ by at most 2.3%, and no mass width by more than 1.8 standard deviations.
- Background candidates in 1,000 Z→bb̄ events agree with Delphes, but the numbers are small.

## Comparison

Same first 1,000 generated events in every column, full reconstruction, photons above 2 GeV. Entries are old engine → new engine.

**Half width of the central 68% of the B mass (MeV), truth-matched**

| | Λγ | K*γ | μμγ | γγ |
|---|---|---|---|---|
| Delphes | 82 ± 5 | 93 ± 4 | 64 ± 3 | 127 ± 5 |
| reference, emulated | 84 → 79 ± 4 | 85 → 89 ± 4 | 66 → 63 ± 3 | 124 → 125 ± 4 |
| crystal | 28 → 30 ± 1 | 27 → 27 ± 1 | 24 → 22 ± 1 | 38 → 37 ± 1 |
| CLD | 109 → 97 ± 5 | 106 → 112 ± 6 | 92 → 89 ± 4 | 169 → 163 ± 5 |
| ALLEGRO | 55 → 58 ± 3 | 56 → 57 ± 2 | 49 → 46 ± 3 | 92 → 86 ± 2 |
| GRAiNITA | 46 → 45 ± 2 | 43 → 47 ± 1 | 33 → 32 ± 2 | 63 → 61 ± 2 |
| best | 19 → 20 ± 1 | 21 → 19 ± 1 | 16 → 16 ± 1 | 25 → 26 ± 1 |

**Events with a truth-matched candidate**

| | Λγ | K*γ | μμγ | γγ |
|---|---|---|---|---|
| Delphes | 520 | 727 | 580 | 839 |
| reference, emulated | 520 → 522 | 726 → 722 | 579 → 584 | 838 → 849 |
| crystal | 520 → 521 | 726 → 726 | 580 → 583 | 838 → 843 |
| CLD | 519 → 522 | 727 → 730 | 573 → 581 | 833 → 852 |
| ALLEGRO | 519 → 523 | 726 → 728 | 579 → 581 | 838 → 853 |
| GRAiNITA | 519 → 521 | 726 → 724 | 580 → 582 | 838 → 834 |
| best | 520 → 519 | 727 → 720 | 579 → 585 | 838 → 847 |

**Unmatched candidates in 1,000 central Z→bb̄ events (candidates in events), new engine**

| | Λγ | K*γ | μμγ | γγ |
|---|---|---|---|---|
| Delphes | 4 in 4 | 222 in 70 | 0 in 0 | 34 in 27 |
| reference, emulated | 4 in 4 | 205 in 66 | 0 in 0 | 32 in 27 |
| crystal | 4 in 4 | 216 in 68 | 0 in 0 | 33 in 27 |

## New possibilities

- **Photon threshold for μμγ:** 659 signal events with a photon above 0.2 GeV, 584 above 2 GeV (+13%, emulated reference). No Z→bb̄ candidate passes in 1,000 events, so the background at low threshold is still unknown.
- **Flavour tagging on the emulated event:** works after a fix found in this validation (rebuilt photons pointed to the first track of the event). Other jet, B score > 0.5, K*γ: 93.6% in Delphes, 93.1% emulated. It is now the default (decision 2).

## Limits

- Width changes below about 10% and count changes below about 1–2% cannot be established with these samples.
- The background comparison cannot show differences below about 10–20% (K*γ, γγ), and says nothing for Λγ and μμγ.
- BDT scores and vetoes were not compared, and no BDT was retrained.
- Tracker, vertex and PID are those of the reference detector in every design.

## PI decisions (2026-12-23)

1. **The whole-event engine with design table v4 is accepted for all chains.** The per-candidate engine is only for reproducing published numbers.
2. **Flavour tagging reads the emulated event** when a design is emulated (now the default). BDTs trained before this date used the original tags: recheck them before applying them to emulated samples.
3. **Bs→φγ: the direction-constrained decay time is the reference**; the vertex-only time is kept for comparison with CEPC and LHCb. Full simulation still has to confirm it.
4. Next: α_γ toys with f(Λb) = 0.084 (`docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md`), then the φγ chain (`docs/BS2PHIGAMMA_CHAIN_2026-12-23.md`).

## Reproduce

`analysis/emulation/validation/run_chains.sh` (`V6=1 CALO_DESIGN=<design>`), then `compare_engines.py REF_DIR NEW_DIR`. Numbers: `docs/data/whole_event_chains_20261223.json`. Outputs: EOS `calo_designs/studies/emulation_v4_validation_20261223/`, made before the photon-track fix; with the fix, the CLD signal outputs are identical in all four chains.
