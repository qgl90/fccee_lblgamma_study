# From simulation to sensitivity: what each mode does today, and one common chain

2026-12-23. For the PI. Published numbers and frozen outputs are as they were.

**Decided by the PI on 2026-12-23:** design table v4 and the whole-event engine for all chains; f(Λb) = 0.084; γγ Z→bb̄ background corrected (problem 2); SM branching fractions as the γγ target. Problems 1 and 2 are updated below.

**Goal.** Every mode follows the same tracked path, so that detector scenarios can be compared fairly:

> simulated sample → Stage 1 candidates → preselection → BDT → scaled dataset (signal + every background) → sensitivity or search reach

**How this was checked.** Code, configs and notes were read, not rerun. Items marked ✔ were checked a second time directly in the code. File sizes and light-flavour rates come from a few files only.

## 1. Where each mode stands

| Mode | Combiner | Rectangular preselection | BDT | Scaled dataset | Final result |
|---|---|---|---|---|---|
| Λb→Λγ | yes | spread over a JSON, an environment variable and offline scripts | yes, optimised cut | **`fccstudy.py yields`** | α_γ toy fit |
| B0, Bs→K*γ | yes | none defined | generic and per design | one-off scripts, Z→bb̄ only | projections; per-design fit blocked by lack of simulated events |
| Bs, B0→γγ | yes | proposed (`config/gg_preselection_v1.json`), not in production | all flavours | one-off script | SM significance and limits |
| Bs, B0→μμγ | yes | none defined | trained, no working point | in a plotting script | none |
| B→πℓℓ | none | none | none | truth acceptance only | rough CP precision |
| B⁺→ℓνγ | separate Python chain | flags in the code | yes | one-off scripts | rate fit |
| Bs, B0→φγ and K*0(K_Sπ0)γ | none | none | none | none | none |

Only Λb→Λγ goes from a config file to a yield table. No mode writes a per-cut efficiency table, and in no mode are signal, background, BDT and vetoes **all** evaluated in the emulated calorimeter.

## 2. Preselections in use today

Common to the first four modes: Delphes `Photon` collection (E ≥ 2 GeV, |η| ≤ 3, 99% efficient), candidate and photon in the same thrust hemisphere. No builder uses PID.

| | Λb→Λγ | K*γ | μμγ | γγ |
|---|---|---|---|---|
| Tracks | opposite charge, not from the PV | opposite charge | opposite-charge Delphes muons | – |
| Mass assignment | closest to m(Λ) ¹ | both Kπ and πK kept | – | – |
| Intermediate mass | 1.1032–1.1282 GeV | 0.896 ± 0.100 GeV | none | – |
| Vertex χ²/ndf | ≤ 9 | ≤ 25 | ≤ 25 | – |
| Displacement | L ≥ 0.3 mm, L/σ ≥ 2, d0/σ ≥ 3 | L/σ ≥ 3 | L/σ ≥ 3 | – |
| b-hadron mass | 4.5–6.5 GeV | 4.5–6.5 GeV | 4.5–6.5 GeV | 4.0–6.5 GeV |
| Other | E(Λb) ≥ 10.5 GeV ² | – | – | proposed: 4.6–6.0 GeV, E ≥ 8.0/2.2 GeV, angle ≤ 1.2, ΔE ≥ −30 GeV, isolation ≤ 10 GeV |
| Soft BDT storage cut | > 0.4 | > 0.05 | none | > 0.05 |
| Signal kept at Stage 1 | 56% of decays | 73% ³ | 59% | about 86% of events |

¹ The December Z→qq̄ campaigns keep both assignments instead ✔. The effect has not been measured.
² Set by an environment variable, not in any reco JSON ✔.
³ From a 1k test of the reference card.

## 3. Problems, most important first

**Could change published or quoted numbers**

1. **f(Λb) = 0.10 exceeds the measured fraction of all b baryons at the Z**, 0.084 ± 0.011 (HFLAV, already in `config/gg_b0_bs_theory_20261211.json`) ✔. With 0.084, Λb signal and feed-down fall by at least 16%.
   **Decided: 0.084.** `config/studies/lbgamma_v5_flb0084.yaml`, same frozen v5 selection: signal 328,223 → 275,707, FoM 490.6 → 438.6 (478.5 → 428.3 with feed-down), background unchanged at 119,387. σ(α_γ) = 0.0042 was obtained with 0.10 and needs new toys. 0.084 counts all b baryons, so it is still an upper value for Λb.
2. **γγ: the Z→bb̄ background is about 8–10% too high** ✔. In `gg_sm_reach.py:255-262` the test candidates get weight 4 and the same events are also counted as a quarter in the exposure. The same pattern was reported in four other γγ scripts. It makes the published reach conservative.
   **Corrected** in new outputs (`docs/data/gg_sm_reach_20261223.json`); the frozen files are unchanged and still reproduce with `--slice-weight 4`. Z→qq̄ falls by 7–9%, and significances rise by 2–3%: B0 6.2 → 6.3 (reference), 5.6 → 5.7 (CLD), 29.2 → 30.1 (crystal). **Update 2026-12-24:** without the light-flavour training events, 6.4, 5.6 and 29.9 (`docs/CODE_REVIEW_FIXES_2026-12-24.md`). Check of the weight: at BDT > 0.5 the corrected test slice agrees with the independent files, ratio 0.96 ± 0.04.
3. **γγ preselection table: light flavours are not comparable with Z→bb̄** ✔. The Z→cc̄/ss̄/ud files already have the BDT > 0.05 cut, the Z→bb̄ files do not.
4. **Λb design comparison uses the reference-detector background in every design** ✔ (`lb_design_yields.py`). In γγ, the background mass and the BDT score are also those of the reference detector.
5. **Very few simulated background events survive.** Λb: 15 Z→bb̄, 3 Z→cc̄, 1 Z→ss̄. K*γ per design: 2–19 in the Bs window. The statistical precision of the background estimate is the limit, not the detector model.
6. **Central Z→bb̄ contains the signal decays.** The central B0→K*γ peak is about 2.4 times the exclusive expectation (documented in the flavour tracker), so signal must be removed by truth, and peaking modes taken from the exclusive samples only.
7. **Soft BDT cuts were trained on Z→bb̄ alone.** For γγ they pass 13–25% of light-flavour events but 0.9% of Z→bb̄. Any later BDT inherits this.

**Bookkeeping**

8. The losses at each event filter are not recorded, only events in and out.
9. Zero or few surviving events are treated in four different ways (floor of 3 events, 2.3 × weight, 95% and 90% limits).
10. γγ and K*γ reach assume 1,000 generated events per file instead of reading the counter.
11. Z→uū/dd̄ is missing from the Λb yields.
12. The L/σ ≥ 3 cut for K*γ loses 7% with our card and 13% with the upstream IDEA card, so a fixed cut mixes tracker and calorimeter effects.

## 4. External inputs with more than one value

| Quantity | Values in use | Spread |
|---|---|---|
| N_Z | 6×10¹² (standard), 5×10¹² (`yield_projection.json`), 1×10¹² (K*γ per design) | ×6 |
| f(Λb) | 0.10, 0.084 (all b baryons) | 19% |
| B(Λb→Λγ) | 7.1×10⁻⁶, 1×10⁻⁵ | 41% |
| B(Z→bb̄) | 0.15, 0.1512 | 0.8% |
| f_d | 0.40, 0.408 | 2% |
| B(B0→K*γ) | 4.14, 4.18, 4.21 ×10⁻⁵ | 1.7% |
| B(Bs→φγ) | 3.4, 3.5 ×10⁻⁵ | 3% |
| B(Λ→pπ) | 0.639, 0.641 | 0.3% |
| α_Λ | 0.754 (fit), 0.642 (generator); known, handled in the closure test | 17% |

The μμγ SM branching fractions exist only inside a plotting script. No Z cross-section or luminosity is used anywhere: N_Z is the only exposure input.

## 5. Proposed common chain

**One card per mode**, `config/modes/<mode>.json`, is the only place where a mode is defined:

| Block | Content |
|---|---|
| `decay` | signal, charge conjugates, parent, decay file, peaking and feed-down modes |
| `combiner` | inputs, PID assumption, mass assignment, mass windows, vertex and displacement cuts |
| `preselection` | rectangular cuts in order, applied before the BDT to signal and all backgrounds alike |
| `selection` | BDT model and cut, vetoes, final mass window |
| `normalisation` | the names of the factors that multiply to the expected yield |
| `result` | observable, bins (q² or decay time), fit or counting experiment, scenario axes (section 6) |

Existing configs stay as they are; the first version of each card reproduces today's selection exactly.

**One file of external inputs**, `config/physics_inputs.json` (proposal, the file does not exist yet): value, uncertainty, source and date for every quantity in section 4, as named sets. `published_v5` freezes today's numbers so old results still reproduce. `sourced_2026` holds the PDG/HFLAV values. Scripts read names, never numbers.

**Tables produced for every mode, sample and calorimeter design**

1. *Cutflow*: generated → each event filter → each combiner cut → each preselection cut → BDT → final window, with per-step and cumulative efficiency, for events and for candidates.
2. *Expected dataset*: signal, feed-down, and Z→bb̄/cc̄/ss̄/ud with raw simulated events, weight, expected yield, statistical uncertainty, and one common rule for few or no surviving events.
3. *Result*: sensitivity or reach per design, listing which inputs come from the emulated design and which from the reference detector.

`fccstudy.py` gets the steps `cutflow`, `yields` (generalised from Λb) and `reach`, all driven by the mode card.

**Rectangular cuts before the BDT.** Stage 1 is smaller than expected: without any BDT cut, all of Z→bb̄ takes about 69 GB for K*γ (157 bytes per input event) and about 19 GB for γγ. So the proposal is to store Stage 1 after the rectangular preselection only, and drop the soft BDT cut. Backgrounds then stay valid when a BDT is retrained, and the efficiency of every cut is known. The preselection is chosen on signal efficiency against each Z→qq̄ flavour, with 95–99% signal efficiency per cut as a starting point.

**New modes** start from a mode card: φγ (K⁺K⁻ in a φ window) and K*0(K_Sπ0)γ (displaced K_S, soft π0). See section 6.

## 6. What each measurement needs from the detector

The mode card also says what the final result depends on, so that each scenario varies the right things (PI, 2026-12-23).

| Mode | Result | Drives the result | Scenario axes |
|---|---|---|---|
| Λb→Λγ | α_γ | mass resolution, Λ vertex, helicity angle | calorimeter design |
| K*0(K⁺π⁻)γ, Bs→K*0γ | branching fractions, A_CP (self-tagged) | mass resolution to separate Bs from B0, K/π assignment | calorimeter design, PID |
| **μμγ** | **reach in dB/dq², in q² bins** | displaced dimuon vertex, **low photon threshold**, mass resolution | calorimeter design × photon threshold, vertex cut |
| γγ | branching fractions, Bs/B0 separation | **B0→π0π0 rejection needed for a target branching fraction**, mass resolution, π0 veto | calorimeter design × soft-photon threshold |
| **Bs→φγ** (B0→φγ: limit) | **time-dependent S, C and A_ΔΓ** | **decay-time resolution**, flavour at production, mass resolution | tracker time resolution × tagging × calorimeter design |
| **B0→K*0(K_Sπ0)γ** (new) | **time-dependent S, C** | B vertex from a displaced K_S, soft π0, flavour at production | K_S vertex resolution × tagging × calorimeter design |

**μμγ: the 2 GeV photon cut removes the high-q² region.** Fraction of signal photons above threshold, from 1,000 generated Bs→μμγ phase-space decays (generator level, no detector):

| q² (GeV²) | Decays | > 0.2 GeV | > 0.5 GeV | > 1 GeV | > 2 GeV |
|---|---|---|---|---|---|
| 1–6 | 322 | 100% | 99% | 98% | 94% |
| 9–15 | 244 | 100% | 99% | 95% | 89% |
| 15–20 | 140 | 99% | 98% | 94% | 82% |
| 20–24 | 52 | 98% | 92% | 88% | 69% |
| 24–27 | 17 | 88% | 65% | 41% | 29% |

The q² bins above are only for the threshold study. For the physics, 1.0 GeV² sits on the φ peak and 9–15 GeV² is charmonium. Proposed bins: up to 2.89 GeV² (with and without the φ), 2–6 for Bs or 1–6 for B0, and above 17.6 GeV².

So for μμγ the *signal* photon threshold is a scenario axis (0.2, 0.5, 1, 2 GeV), not only the veto photons. This needs the whole-event emulation, because the central samples store no selected photons below 2 GeV. The combinatorial background at low threshold must be measured on the same Z→qq̄ events. μμγ Stage 1 is only about 3 bytes per input event, so there is room.

**Time-dependent modes.** Flavour tagging answers "was it a Bs or an anti-Bs at production?". The final state φγ does not tell, so S and C need a tag; A_ΔΓ can be measured without one. The oscillation amplitude is reduced by exp(−(Δm σ_t)²/2):

| σ_t | Bs (Δm = 17.77 ps⁻¹) | B0 (Δm = 0.507 ps⁻¹) |
|---|---|---|
| 20 fs | 0.94 | 1.00 |
| 50 fs | 0.67 | 1.00 |
| 80 fs | 0.36 | 1.00 |
| 100 fs | 0.21 | 1.00 |

- **Bs→φγ** depends strongly on σ_t. The K⁺K⁻ pair from the φ opens very little, which can degrade the vertex along the flight direction. First measurement with our own simulation: `docs/PHIGAMMA_DECAY_TIME_2026-12-23.md`.
- **K_Sπ0γ** oscillates slowly, so σ_t matters little for Δm; the vertex efficiency and the π0 matter more.
- The decay time is t = L·m/p. The vertex part (L) comes from the tracker; the calorimeter enters through p.

Injected assumptions, all as named scenarios: σ_t as simulated, and scaled by fixed factors; tagging described by efficiency ε and mistag ω, with ε(1−2ω)² = 23.6%, 37.4% and 50%, plus a scan. Tagging is applied when the toy datasets are made, never in Stage 1.

### γγ: how much π0π0 rejection is needed

B0→π0π0→4γ has a branching fraction of 1.43×10⁻⁶, **105 times** the SM B0→γγ value (1.35×10⁻⁸). Define κ = efficiency(π0π0) / efficiency(γγ) in the 4.6–6.0 GeV window after all cuts. Then the number of π0π0 per signal event is 105 κ at the SM value. This makes the requirement one number per target branching fraction.

Frozen candidates of 2026-12-12 with the corrected Z→bb̄ weight, `studies/calo_designs/gg_pi0pi0_requirement.py`, `docs/data/gg_pi0pi0_requirement_slicefix_20261223.json`. The π0π0 yield is known to 13% (PDG); the fit uses the mass shape. "5σ" means BF / σ(BF) = 5.

| Design | κ today | π0π0 per SM signal, full window | same, within ±2 mass widths | largest κ for 5σ at SM | smallest BF at 5σ today | same, no π0π0 at all |
|---|---|---|---|---|---|---|
| reference | 0.17 | 18 | 6.2 | 0.37 | 1.25×10⁻⁸ | 9.8×10⁻⁹ |
| CLD | 0.058 | 6.2 | 2.5 | **0.028 (not met)** | 1.44×10⁻⁸ | 1.13×10⁻⁸ |
| ALLEGRO | 0.079 | 8.3 | 0.95 | > 1 | 5.1×10⁻⁹ | 4.9×10⁻⁹ |
| GRAiNITA | 0.082 | 8.6 | 0.60 | > 1 | 3.5×10⁻⁹ | 3.3×10⁻⁹ |
| crystal | 0.075 | 7.9 | 0.22 | > 1 | 2.25×10⁻⁹ | 2.15×10⁻⁹ |
| best | 0.074 | 7.8 | 0.09 | > 1 | 1.68×10⁻⁹ | 1.59×10⁻⁹ |

- **Only CLD misses the requirement at the SM value.** It needs about 2.1 times more rejection, or a π0π0 yield known to about 2% instead of 13% (for example measured with resolved π0π0). The reference passes with a margin of 2.2. In both, the two mass peaks overlap.
- **With good mass resolution, π0π0 is separated by mass**: its peak sits near 4.86–4.90 GeV, because two photons are lost. Removing it completely improves the reach by about 5% or less.
- **Below the last column, π0π0 rejection does not help.** Z→qq̄ background sets that floor. The SM value is uncertain by +92% −55% (`docs/NEW_PHYSICS_REVIEW_2026-12-23.md`, section 4.5). **At its lower edge, 6.1×10⁻⁹, the reference and CLD miss 5σ even with no π0π0; the other four designs reach it.**
- Limits of this estimate: fixed mass shapes, BDT score and Z→qq̄ mass from the reference detector, and no gain from the π0 veto counted for π0π0 (it can remove about 27–29% of the π0 pairs). The π0π0 shape in the low-mass tail matters most and has no uncertainty here.

**Proposed use.** The γγ mode card states the target branching fraction first. The required κ follows from it, and preselection, π0 veto and BDT are then tuned to meet it, per design.

## 7. Order of work

1. Mode cards and tables for K*γ first, together with its move to the whole-event emulation. K*γ is the test case because φγ and K_Sπ0γ reuse most of it.
2. External inputs file, with `published_v5` checked against the published Λb yields.
3. Λb, μμγ, γγ on the same cards.
4. φγ: 1k simulation, decay-time resolution, then tagging scenarios. K_Sπ0γ after it.
5. Large Z→qq̄ production only once the preselections are approved.
