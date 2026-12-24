# Bs→φγ: BDT on its own Z→bb̄ background, with and without decay length

> **Update:** the full sample (44 times more background) is in [BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md](BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md). At 90% signal σ(S) grows by 1.51 and 1.33 instead of 1.43 and 1.30.

2026-12-24. For the PI. Replaces the stand-in background numbers of [23 December](BS2PHIGAMMA_BDT_WORKFLOW_2026-12-23.md).

## Question

How much Z→bb̄ does a BDT reject on real φγ candidates, and is the decay length needed?

## Answer

- **The 10⁻³ goal is passed with a wide margin.** At 95% signal, 8×10⁻⁵ of Z→bb̄ events remain without decay length and 9×10⁻⁶ with it.
- **Leaving out the decay length costs about 10% on σ(S)** if event-shape variables are added: it grows by 1.43 instead of 1.30 at 90% signal. In return the efficiency does not depend on the decay time. With decay length, early decays are lost.
- **At 90% signal, more than half of what is left under the peak has a photon from a b hadron**, mainly B⁰→K*⁰γ (11 of 19 candidates). A tighter BDT does not remove these.

## Samples

Study `bs2phigamma_v7_100k_20261224`, selection `config/bs2phigamma_reco_v7.json`, reference detector.

| | Processed | Kept events | Candidates |
|---|---|---|---|
| Signal | 100,000 | 82,652, of which 81,252 with the true candidate | 102,307 |
| Z→bb̄ | 10,000,000 | 66,508 | 107,083 |

The 41 Z→bb̄ events with a true φγ decay are taken out of the background. Training uses two halves; each event is scored by the BDT that did not see it, so all 10 million events are test events.

## Result

Signal kept is relative to the preselection; multiply by 0.813 for generated decays. Peak: ±208 MeV around the Bs mass.

| Variables | Signal kept | Z→bb̄ events left | per Z→bb̄ event | in the peak | σ(S) grows by |
|---|---|---|---|---|---|
| without decay length | 95% | 799 | 8.0×10⁻⁵ | 151 | 2.8 |
| | 85% | 141 | 1.4×10⁻⁵ | 25 | 1.6 |
| **without, plus event shape** | 95% | 220 | 2.2×10⁻⁵ | 38 | 1.6 |
| | 90% | 103 | 1.0×10⁻⁵ | 19 | **1.4** |
| | 85% | 62 | 6.2×10⁻⁶ | 14 | 1.4 |
| with decay length | 95% | 91 | 9.1×10⁻⁶ | 17 | 1.3 |
| | 90% | 52 | 5.2×10⁻⁶ | 12 | 1.3 |
| | 85% | 39 | 3.9×10⁻⁶ | 12 | 1.4 |
| with, plus event shape | 95% | 68 | 6.8×10⁻⁶ | 16 | 1.3 |
| with, plus jet flavour | 95% | 66 | 6.6×10⁻⁶ | 13 | 1.3 |

With 12 to 19 events in the peak, each background is uncertain by 23 to 29%. The two BDTs are tested on the same events, so their difference is better known: at 90% signal, all 12 events left by the BDT with decay length are also left by the one without (plus event shape), which leaves 7 more.

Growth is √((1+B/S)·S₀/S) for 6×10¹² Z, with S₀ the signal before the BDT. It uses no mass shape and assumes that the background does not oscillate.

## Decay time

Signal kept in bins of true decay time, at 95% overall (errors 0.1 to 0.3%):

| ps | 0–0.5 | 0.5–1 | 1–2 | 2–4 | above 4 |
|---|---|---|---|---|---|
| without, plus event shape | 95.0% | 95.0% | 94.9% | 95.1% | 94.7% |
| with decay length | 90.3% | 96.4% | 96.8% | 97.6% | 96.9% |

At 85% overall, the BDT with decay length keeps 77% below 0.5 ps and 87 to 90% above.

## What remains in the peak

BDT without decay length plus event shape:

| Signal kept | Candidates in the peak | K*⁰→Kπ with a photon from a b hadron | other pair with a photon from a b hadron | the rest | within 10 MeV of the φ mass |
|---|---|---|---|---|---|
| 95% | 39 | 8 | 7 | 24 | 15 |
| 90% | 19 | 7 | 4 | 8 | 5 |
| 85% | 14 | 7 | 3 | 4 | 5 |

The central sample has about 2.4 times the expected B⁰→K*⁰γ rate (open question), so this part is probably overestimated. True φγ decays show a smaller excess in the same direction: 41 events pass the preselection, about 27 are expected.

## Checks

- **Different productions:** the signal is our own simulation, the background is central. The BDT without decay length plus event shape keeps 40 of the 41 true central φγ events at 95% and 35 (85%) at 85%, as expected.
- **Training against test:** area under the curve 0.9996 against 0.9990. There is some overtraining; the numbers above are from the test side.
- **Mass:** the masses are not training variables. At 95% signal the surviving background shows no bump at the Bs mass that the cut would have created. The K*⁰γ part does peak near the B mass, so a mass fit alone will not remove it.

## Limits

- The reference detector only, without particle identification.
- Z→cc̄ and light quarks are not included (your assumption: removed by flavour tagging).
- The stand-in gave 4.9×10⁻⁴ and, with jet flavour, 6.4×10⁻⁵ at 95%. Its signal efficiency was relative to the older selection without the 15 GeV cut, and its candidates had another mass window; I did not separate these effects.

## Proposal

1. **No storage BDT.** The preselection alone would give about 7 GB for all 440 million events, at about 800 core-hours reserved. This keeps every BDT choice open.
2. **Analysis BDT: without decay length, plus event shape**, at about 90% signal.
3. **Then** the ±10 MeV φ window and kaon identification, which act on what the BDT cannot remove. The full sample gives 44 times more events to measure this.

## Models and full sample

- Models, inputs, cuts and test scores: `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/bdt_models/bs2phigamma_vs_zbb/v1_20261224_recov7_refIDEA/` (PI choice of place; a new training gets a new version folder).
- Rest of the Z→bb̄ sample, preselection only: `config/studies/bs2phigamma_v7_zbb_full_20261224.yaml`, central files 100–4397. Finished: with files 0–99, 438,738,637 events processed, 2,910,824 kept (0.66%), 4,695,492 candidates, 6.9 GB. 1,574 kept events have a true φγ decay (about 1,176 expected) and must be removed from the background. Counts: `docs/data/bs2phigamma_v7_zbb_full_counts_20261224.json`. Results: see the update at the top.

## Reproduce

```
nice myenv/bin/python studies/phigamma/train_phigamma_bdt.py --out docs/data/bs2phigamma_bdt_20261224.json --scores SCORES.npz --models MODELS
nice myenv/bin/python studies/phigamma/bdt_survivors.py --scores SCORES.npz --bdt docs/data/bs2phigamma_bdt_20261224.json --out docs/data/bs2phigamma_bdt_survivors_20261224.json
```
