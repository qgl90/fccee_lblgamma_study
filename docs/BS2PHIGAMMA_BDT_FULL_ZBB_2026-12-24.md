# Bs→φγ: BDT on the full Z→bb̄ sample, φ window, kaon identification, and calorimeter dependence

2026-12-24. For the PI. Follows [BS2PHIGAMMA_BDT_2026-12-24.md](BS2PHIGAMMA_BDT_2026-12-24.md); same frozen models (v1) and cuts, 44 times more background.

## Questions

What remains under the Bs peak, what removes it, and does the BDT depend on the emulated calorimeter?

## Answer

- **σ(S) grows by 1.51 ± 0.01** at 90% signal with the recommended BDT (no decay length, plus event shape). The first 10 million events gave 1.43.
- **A ±10 MeV φ window brings it to 1.34, perfect kaon identification to 1.16.** With kaon identification the φ window brings nothing more.
- **Signal efficiency of the BDT does not depend on the calorimeter design** within about 1%. The background per design is not measured yet.

## Background under the peak

438,738,637 Z→bb̄ events, true φγ events removed. BDT cut at 90% signal, ±208 MeV around the Bs mass. "Signal kept" is relative to the preselected signal in the peak.

| BDT | Extra cut | Signal kept | Events in the peak | of which B⁰→K*⁰γ-like | σ(S) grows by |
|---|---|---|---|---|---|
| **no decay length, plus shape** | none | 89.6% | 1,051 | 332 | 1.51 |
| | φ ±10 MeV | 81.2% | 412 | 78 | 1.34 |
| | kaon ID | 89.6% | 198 | 0 | **1.16** |
| | both | 81.2% | 160 | 0 | 1.20 |
| with decay length | none | 89.7% | 603 | 338 | 1.33 |
| | φ ±10 MeV | 81.2% | 216 | 72 | 1.23 |
| | kaon ID | 89.7% | 93 | 0 | 1.10 |

Statistical errors on the growth are 0.005 to 0.012.

- Leaving out the decay length costs 13% on σ(S) with the BDT alone, 8% with the φ window, 5% with kaon identification.
- ±10 MeV is the best window: 1.37 at ±5, 1.34 at ±7 and ±10, 1.36 at ±15, 1.51 at ±30 MeV.
- "Kaon ID" means that both tracks are true kaons with the right charge: a perfect detector, so an upper limit of the gain.
- With kaon ID, almost half of what is left is a real φ with a photon from π⁰ or η (92 of 198). A π⁰/η veto is the next tool.
- The central sample has about 2.4 times too much B⁰→K*⁰γ (open question). Scaling it down changes 1.51 to 1.44 and 1.34 to 1.31.

σ(S) = 0.0023 without background becomes about 0.0035, 0.0031 with the φ window, and 0.0027 with perfect kaon ID. This is a projection by counting: no mass fit, and a background that does not oscillate.

## Does the BDT depend on the calorimeter emulation?

It is trained on the reference detector only. Its inputs do contain the calorimeter: photon energy and direction, B momentum, energy balance, and energy around the candidate. The same 1,000 generated decays were passed through each emulated design, with the frozen BDT and cut:

| Design | Selected | Mass width | Kept, no decay length plus shape | Kept, with decay length |
|---|---|---|---|---|
| reference | 801 | 94 MeV | 89.4% | 89.6% |
| reference, emulated | 800 | 91 MeV | 88.9% | 89.5% |
| CLD | 806 | 104 MeV | 89.0% | 89.2% |
| ALLEGRO | 808 | 55 MeV | 89.4% | 89.1% |
| GRAiNITA | 805 | 42 MeV | 88.6% | 89.7% |
| crystal | 805 | 25 MeV | 88.6% | 89.2% |
| best case | 810 | 18 MeV | 89.1% | 89.5% |

For the recommended BDT at most 5 decays change side in any design. **So the signal side of the frozen BDT can be used for all designs.**

**Not measured: the background per design.** It should differ, for two reasons. A narrower mass peak needs a narrower window, and the smooth background shrinks with it. (Correction, 2026-12-25: B⁰→K*⁰γ does **not** separate from the Bs. With the pion taken as a kaon it sits at about 5.35 GeV. Measured in [BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md](BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md).) The BDT may also be less than optimal for another design until it is retrained there.

## Limits

- The numbers above use the mass window of the reference detector.
- Z→cc̄ and light quarks are not included.
- Emulation changes the calorimeter only; tracker and vertex detector are those of the reference.

## Decision needed

Run the preselection on 10 million Z→bb̄ events for each emulated design (6 designs, 600 jobs, about 110 core-hours, about 1 GB). It would show the background per design and whether a BDT retrained per design does better.

## Reproduce

```
python studies/phigamma/apply_phigamma_bdt.py --files LIST --part k/3 --out zbb_part<k>.npz        # on lxplus
python studies/phigamma/apply_phigamma_bdt.py --files SIGNAL_LIST --keep 0 --out signal.npz
python studies/phigamma/full_zbb_background.py --zbb zbb_part?.npz --signal signal.npz --out docs/data/bs2phigamma_bdt_full_zbb_20261224.json
python studies/phigamma/bdt_design_dependence.py --dir DIR --out docs/data/bs2phigamma_bdt_designs_20261224.json
```

Selected candidates on EOS, under `calo_designs/studies/`: `bs2phigamma_v7_zbb_full_20261224/bdt_v1_candidates/`, `bs2phigamma_v7_100k_20261224/bdt_v1_candidates/signal.npz` and `bs2phigamma_v7_100k_20261224/design_check_1k/`.
Check: on files 0–99 the stored models give exactly the event counts of the training study.
