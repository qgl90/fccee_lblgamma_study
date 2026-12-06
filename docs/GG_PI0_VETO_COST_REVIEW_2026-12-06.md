# Review note: B → γγ π0/η veto, signal cost vs partner threshold (2026-12-06)

**Question.** The Z→bb γγ fakes are mostly π0/η photons with the partner below 2 GeV
(`docs/data/gg_pi0_followups_20261206.json`). If the veto partner threshold t is lowered, how much
signal does a π0/η veto lose to random soft photons, and how much Z→bb does the real veto remove?

**Setup** (`studies/mva/gg_pi0_veto.py`, output `docs/data/gg_pi0_veto_cost_20261206.json`):
- **Selection** (same as the follow-ups): γγ BDT > 0.4 (`/tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg`),
  idea_delphes emulated m(γγ) in 4.9–5.7 GeV, test split.
- **Samples:**
  - signal: `sig_v5_mva_gg`, truth-matched, 20,871 B0→γγ and 20,694 Bs→γγ candidates
    (41,565/41,565 events mapped uniquely with `entry_map`);
  - Z→bb: the 8,068 cut0p4 records (4.1×10⁸ effective Z→bb events).
- **Partners.** All type-22 reconstructed neutrals except the two candidate photons, E > t.
  - The Delphes `Photon` collection used for the candidates stops at 2 GeV.
  - The neutrals below 2 GeV are MC photons (checked on bd2gammagamma chunk 0).
  - About 15 partners above 0.1 GeV per signal photon.
- **Veto.** The candidate is removed if either photon has m(γ, partner) in a window:
  - π0 window 0.101–0.182 GeV, η window 0.507–0.594 GeV;
  - both windows are the 5–95% quantiles of the true pairs in Z→bb (partner found from the MC sibling's reco energy).

**Result** (vetoed fractions; Z→bb bound = true partner reconstructed above t):

| t [GeV] | π0 veto: B0 / Bs lost | π0 veto: Z→bb removed | π0+η: B0 / Bs lost | π0+η: Z→bb removed | bound |
|---|---|---|---|---|---|
| 0.1 | 12.4 / 11.0% | 77% | 47 / 41% | 93% | 88% |
| 0.2 | 8.8 / 7.6% | 67% | 36 / 32% | 86% | 80% |
| 0.3 | 6.4 / 5.5% | 59% | 28 / 24% | 80% | 74% |
| 0.5 | 3.0 / 2.5% | 47% | 15 / 12% | 67% | 63% |
| 1.0 | 0.8 / 0.5% | 29% | 3.7 / 2.2% | 44% | 43% |
| 2.0 | 0.2 / 0.1% | 13% | 0.9 / 0.4% | 20% | 22% |

**Separate thresholds.**
- The η window costs much more signal at a low threshold (random pairs near 0.55 GeV are frequent),
  so the η veto needs its own, higher threshold.
- The figure of merit is εs/√εb (mean of B0 and Bs; background-dominated limit):
  - π0 0.5 GeV alone: 1.34;
  - π0 0.2 GeV alone: 1.61; with η 1 GeV: 1.81;
  - π0 0.1 GeV alone: 1.85; with η 1 GeV: 2.10 (signal kept 85–88%, Z→bb kept 17%); with η 0.5 GeV: 2.15.
- The full grid is in the JSON (`combined`).

**Limitations.**
- **Delphes IDEA only.** Partner energies and pair masses are not emulated per calorimeter design.
  Delphes neutral photons go down to 0.05 GeV with full efficiency and no noise, so the results below
  ~0.5 GeV are optimistic. In a real calorimeter, noise, soft-photon efficiency and resolution set
  the usable t and the window width.
- **BDT not re-optimised** together with the veto; the BDT already removes most of the resolved topology.
- **Z→bb statistics:** 8,068 candidates.
- **Windows** were defined on the same Z→bb sample (5–95%); they are not tuned per t.

**Proposed next step (PI decision).**
- Adopt as a named scenario a π0 veto (t between 0.1 and 0.5 GeV) plus an η veto (0.5–1 GeV).
- Before quoting per-design numbers, add the per-design soft-photon response (threshold,
  efficiency, resolution) for the partners.
- Then re-optimise the BDT cut with the veto applied.

## Per-design emulation of the soft photons (PI request 2026-12-06)

**Request.** The soft photons need a handle on the cutoff, together with the resolution terms and
the granularity, which separate resolved from unresolved π0.

**Method** (`studies/mva/gg_pi0_veto_designs.py`, output `docs/data/gg_pi0_veto_designs_20261206.json`):
- **Photons.** All final-state MC photons with |η| ≤ 3, i.e. the whole event, not only the candidate
  and its own siblings as in `calo_emulation.h`.
- **Clustering** per design with the design granularity: same η–φ tower, or within merge_size at the
  ECAL face, seeded in descending energy.
- **Smearing** with the design's stochastic, constant, noise and angular terms (`config/calo_designs_v1.json`).
- **Cutoff t** on the smeared cluster energy for the partners: scanned at 0.05, 0.1, 0.2, 0.3, 0.5, 1 and 2 GeV.
- **Noise** 2 MeV (config), 20 MeV and 50 MeV for every design.
- **Windows** per configuration from its own true pairs.
- **Selection** per design: its own emulated mass window. 222,786 Z→bb and 758,772 signal
  (candidate × configuration) rows.
- **Closure.** idea_delphes reproduces the Delphes-partner signal loss: 13.8 / 8.9 / 2.6% against
  13.2 / 9.2 / 3.2% at 0.1 / 0.2 / 0.5 GeV.

**Result** (π0 veto, noise 2 MeV; signal lost = mean of B0 and Bs):

| design | π0 window [GeV] | merged at 0.2 GeV | t = 0.1: signal lost / Z→bb removed | t = 0.2 | t = 0.5 |
|---|---|---|---|---|---|
| idea_delphes | 0.101–0.187 | 1.2% | 12.3 / 78% | 8.7 / 68% | 2.9 / 48% |
| idea_crystal | 0.095–0.197 | 1.0% | 14.9 / 78% | 10.6 / 68% | 3.6 / 48% |
| cld | 0.105–0.171 | 0.4% | 9.2 / 75% | 6.4 / 68% | 2.3 / 52% |
| allegro | 0.115–0.160 | 0.4% | 6.6 / 74% | 4.6 / 67% | 1.5 / 49% |
| grainita | 0.109–0.166 | 1.1% | 8.2 / 75% | 5.7 / 67% | 1.9 / 48% |
| best | 0.121–0.150 | 0.4% | 4.1 / 73% | 2.9 / 64% | 1.0 / 45% |

- **Rejection versus cost.** The Z→bb rejection at a given cutoff is design-independent; the signal
  cost is not. The cost follows the π0 mass resolution, which for a soft partner at small opening
  angle is driven by the angular term. So idea_crystal (3%/√E, 7.5 mrad) is worse than cld (17%/√E, 2 mrad).
- **Noise 2 → 50 MeV:** +1 to +2 points of signal loss at 0.2 GeV (idea_delphes 8.7 → 10.1%,
  best 2.9 → 5.1%).
- **Merged partners:** at most 2.2% for all granularities.
- **Best π0 + η combination:** εs/√εb = 2.3–2.5 for every design, at the lowest cutoff scanned (π0 0.05, η 0.5 GeV).
  The windows adapt to the resolution, so the figure of merit does not separate the designs; the
  signal cost at a fixed cutoff does.

**Limitations.**
- No fake clusters from noise (smearing only). With a 50 MeV noise term, cutoffs below ~0.15 GeV are not credible.
- Not modelled: charged-hadron and electron showers and their overlaps, conversions, cluster splitting.
- The design angular terms are indicative; the crystal 7.5 mrad drives its result.
- BDT not re-optimised with the veto.

**Proposed next step (PI decision).**
- Fix the angular resolution per design, energy-dependent (the ALFA-card form already exists in
  `calo_emulation.h`), and add noise fake clusters.
- Then adopt the veto as a named scenario and re-optimise the BDT cut with it.
