# Bs→φγ: rejecting the Z→bb̄ background

> **Update, 2026-12-24:** measured on the right background in [BS2PHIGAMMA_BDT_2026-12-24.md](BS2PHIGAMMA_BDT_2026-12-24.md). The BDT numbers below use the stand-in and are superseded.

2026-12-23. For the PI. A 10⁻³ preselection is reached; the larger training sample needs approval.

## Question

Can simple cuts and a BDT reduce Z→bb̄ by at least 1,000 at good signal efficiency, so that the whole Z→bb̄ sample can be processed without filling the disk?

## Answer

- **Yes, for storage.** At 95% signal efficiency (relative to the v6 storage selection) a BDT leaves 5×10⁻⁴ of Z→bb̄ events without decay-length variables, and 6×10⁻⁵ with them.
- **No, for the measurement.** At 10⁻³ the background is far larger than the signal. Counting it makes σ(S) 2 to 4 times larger than the background-free projection.
- **The disk problem is already solved by one cut.** Requiring E(B) > 15 GeV keeps 98.2% of the signal and 0.6% of Z→bb̄ events. The full sample would take about 6 GB.

These BDT numbers use a stand-in background (see Samples).

## Proposed workflow

1. **Fast preselection**, `config/bs2phigamma_reco_v7.json`: the v6 cuts plus E(B) > 15 GeV. A cheap test on measured momenta runs before the vertex fit and the thrust axis.
2. **Flavour tag of the other jet** against Z→cc̄ and light quarks.
3. **Storage BDT without decay-length variables**, so that the decay-time shape is kept.
4. **Analysis BDT with all variables**, as a named alternative, with its efficiency against decay time measured on signal simulation.
5. **Then** the φ mass window, peaking backgrounds (K*⁰γ, φπ⁰) and the working point, per calorimeter design.

## Samples

| Use | Sample | Size |
|---|---|---|
| Timing, preselection | central Z→bb̄, `events_000083138` | 1,000 events, 104 φγ candidates (v6) |
| Signal test | `bs2phigamma_v6_chain_20261223` | 1,000 decays, 835 selected and matched |
| BDT training and background test (**stand-in**) | existing K*⁰γ-chain tuples: K*⁰γ signal, Z→bb̄ files 0–59 | 6M Z→bb̄ events, half for the test; 191,863 test events have a candidate |

No new large sample was processed. The stand-in has the same topology and variables, but a Kπ mass window and a flight-significance cut at 3. Truth-matched K*⁰γ is removed from it.

## Which variables reject background

Events left at a fixed φγ signal efficiency, per Z→bb̄ event in the stand-in:

| Variables | 95% | 85% |
|---|---|---|
| momenta only | 1.1×10⁻³ | 1.8×10⁻⁴ |
| hemisphere activity, energy balance, isolation | 2.4×10⁻³ | 3.9×10⁻⁴ |
| flight, impact parameters, pointing | 1.2×10⁻³ | 1.5×10⁻⁴ |
| **no decay length**: momenta, activity, vertex quality | **4.9×10⁻⁴** | **9.8×10⁻⁵** |
| the same plus flavour tag | 2.8×10⁻⁴ | 8.3×10⁻⁵ |
| **all** | **6.4×10⁻⁵** (191 events) | **2.0×10⁻⁵** (61 events) |

Per event *with a candidate*, only the full set reaches 10⁻³ at 95%.

- Without decay length, the B momentum carries 56% of the BDT gain and the energy balance 26%. With all variables, pointing carries 76%.
- **Decay-length variables bias the decay time.** At 95% overall, the full BDT keeps 85% of decays below 0.5 ps and 98–100% above. Without them the efficiency is 90–98% with no trend visible in 835 decays.

## What it means for σ(S)

6×10¹² Z, reference detector, candidates within ±208 MeV of the Bs mass:

| BDT | Signal kept | Signal | Background | σ(S) grows by |
|---|---|---|---|---|
| no decay length | 95% | 2.3M | 103M | 7.0 |
| no decay length | 85% | 2.1M | 22M | 3.7 |
| all | 95% | 2.3M | 12M | 2.6 |
| all | 90% | 2.2M | 5M | 2.0 |
| all | 80% | 1.9M | 3M (10 simulated events) | 1.8 |

The factor is √((1+B/S)/ε). It counts events only: no mass or time shape is used, and the background is assumed not to oscillate.

## Cost

| | v6 | v7 |
|---|---|---|
| Time per event, start-up removed | 120–141 ms | 1–5 ms |
| 440M central events | about 15,600 CPU hours | 150–550 CPU hours |
| Disk | about 46 GB | about 6 GB (6 kept events, ±40%) |

v7 times are dominated by the 36 s start-up, so the range is wide. Earlier K*⁰γ batch jobs needed 2.0–2.6 CPU hours per 100,000 events, less than the v6 estimate made here on a busy machine.

## Checks

- v6 rerun on signal and Z→bb̄: 91 branches, none changed.
- v7 against v6 with E(B) > 15 GeV on the same events: same events, 52 candidate branches identical.
- K*⁰γ chain after the shared builder change, signal and Z→bb̄: 125 branches each, none changed.
- Signal kept by E(B) > 15 GeV in five decay-time bins: 97.5, 97.8, 98.5, 99.4, 98.1%.
- Your light-flavour assumption, on K*⁰γ-chain tuples after a loose BDT cut: tag > 0.9 on the other jet keeps 87% of signal, 69% of Z→bb̄, 0.40% of Z→cc̄, 0.34% of Z→ss̄ and 0.45% of Z→uū/dd̄.

## Limits

- Stand-in background; the φγ sample has too few candidates to confirm the BDT rejection.
- v7 also stores thrust-axis angles, cone and same-side energies, other displaced tracks and the φ helicity angle. They are **not yet in these BDTs**. With 16 Z→bb̄ candidates they look useful, no more.
- Reference detector only.

## Decision needed

Run v7 on 100 central Z→bb̄ files (10M events, 3–13 CPU hours, about 0.2 GB, about 60,000 kept events) and simulate 100,000 φγ decays (about 2 CPU hours). This trains and tests the BDT on the right background. The full 440M events would follow only after that result.

## Reproduce

```
nice myenv/bin/python studies/phigamma/bdt_group_study.py --files 60 --out docs/data/bs2phigamma_bdt_groups_20261223.json
nice myenv/bin/python studies/phigamma/light_flavour_tagging.py --out docs/data/light_flavour_tagging_20261223.json
nice myenv/bin/python studies/phigamma/review_plot_data.py --out docs/data/review_plot_data_20261223.json
```

Timing: `docs/data/bs2phigamma_preselection_timing_20261223.json`.
