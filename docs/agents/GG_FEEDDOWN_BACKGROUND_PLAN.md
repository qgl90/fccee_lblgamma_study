# B0/Bs -> gamma gamma: feed-down and specific-background plan

Status: **partially executed** (2026-12-12). BG-1 and BG-9 are complete;
BG-2/3/4/5/6/7/8 remain. The current frozen reference is the all-flavour
`docs/data/gg_sm_reach_20261212.json`; the Zbb-only
`docs/data/gg_sm_reach_20261210.json` is retained as historical closure.

This note turns the remaining E2/E5 gaps into an ordered, testable programme.
Machine-readable inventory and work packages:
`docs/data/gg_background_plan_20261212.json` (regenerate with
`studies/calo_designs/gg_background_plan.py`). The PI-facing summary is the
standalone site page `gg_systematics.html`.

## 1. What exists now

The 1k pilot has all six neutral feed-down modes, but no BDT features or scores.
The 100k campaign has complete Stage 1 only for B0 -> gamma gamma,
Bs -> gamma gamma and B0 -> pi0 pi0; the other five neutral modes have no
Stage 0. No 100k Stage-1 tree carries MVA features.

| Mode | 100k Stage 0 | 100k Stage 1 | 1k pilot | Production status |
|---|---:|---:|---:|---|
| B0 -> gamma gamma | 100 | 100 | yes | Stage 1 without MVA |
| Bs -> gamma gamma | external | 100 | yes | external Stage 0, Stage 1 without MVA |
| B0 -> pi0 pi0 | 100 | 100 | yes | Stage 1 without MVA |
| Bs -> pi0 pi0 | 0 | 0 | yes | missing Stage 0 |
| B0 -> pi0 eta | 0 | 0 | yes | missing Stage 0 |
| Bs -> pi0 eta | 0 | 0 | yes | missing Stage 0 |
| B0 -> eta eta | 0 | 0 | yes | missing Stage 0 |
| Bs -> eta eta | 0 | 0 | yes | missing Stage 0 |

The 1k pilot candidate-tree event counts are 392--868 per mode; candidate rows are 469--954.
They establish that the forced decay files and candidate builder work; they do
not provide a likelihood shape.

## 2. Physics ordering

1. **Neutral feed-down first.** B0/Bs -> pi0 pi0, pi0 eta and eta eta have two
   real photons. They can produce a peak under the signal after one photon is
   merged, lost or mis-measured. The frozen fit includes only B0 -> pi0 pi0.
2. **Radiative and partially reconstructed second.** B -> pi0 gamma and
   B -> eta gamma contain a real photon plus a pi0/eta pair. B -> K* gamma,
   phi gamma and rho gamma contain only one photon in the B decay; a
   gamma gamma candidate needs a second photon from the rest of the event.
   A forced one-photon sample cannot model that background by itself. Use the
   inclusive Zbb sample with truth labels, and a K pi gamma / K K gamma control
   region.
3. **Charm, light-flavour, conversions and mis-ID third.** The frozen model
   assumes perfect photon ID and equal light-flavour veto efficiency. These are
   scenario assumptions. Measure them in control regions and expose a named
   mis-ID/conversion scenario.
4. **Fit integration last, one group at a time.** Recover the frozen closure
   with all new components disabled before adding any of them.

## 3. Work packages

### P0: BG-1 truth-label the inclusive Z -> qqbar candidates — **complete**

Outputs: `docs/data/gg_background_decomposition_20261212.json` and
`studies/calo_designs/figures/gg_background_decomposition_20261212.png`.
All 1,116,215 inclusive candidate-cache rows were joined exactly to the
1,314,698 truth rows (zero missing, zero stale, zero score/mass mismatch).
The weighted class sums close to the frozen Z background
(7.47983501e9 events before the π0/η veto). Light-flavour combinatorial
dominates (87.0% at BDT > 0.4; 73.3% at > 0.9999), followed by
mis-ID/unmatched, other, charm combinatorial and charm-neutral. This is a
truth decomposition of existing inclusive candidates, not a fitted component.

Input: `/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet` and the
frozen Stage-1 trees. Assign one truth class per candidate: direct signal,
pi0/eta feed-down, radiative, partially reconstructed, charm, light-flavour
combinatorial, conversion/mis-ID, other. Truth is used only after candidate
construction. Produce raw and expected yields in the B0 and Bs windows, with
the denominator of every efficiency. The class sums must close to the frozen
total Z yield. This is the fastest way to quantify backgrounds that already
exist in the inclusive sample.

### P0: BG-2 finish the five 100k neutral Stage-0 samples

Inputs: `config/studies/b2gammagamma_v5_calo_100k.yaml` and the five existing
EvtGen files. First run a bounded 1k smoke test per missing mode. After PI
approval, generate 100k into a new output root; do not overwrite
`b2gammagamma_v5_calo_100k`. Acceptance: 100/100 valid chunks, 1,000 generated
events per chunk, readable EDM4hep, no duplicate entries.

### P0: BG-3 apply the frozen BDT and the named veto

The pilot trees have no MVA branches. `config/studies/b2gammagamma_v5_mva_pilot.yaml`
is prepared as a new 1k, MVA-enabled scenario with new seeds; it does not
overwrite the existing pilot. Run it first and verify the saved score against
the frozen model on common signal candidates. Then extend to the 100k
feed-down samples. Measure unique-event acceptance after BDT and
`pi0_0p2_eta_1p0` in the B0/Bs windows and sidebands, per design. Produce
per-mode templates and a normalisation table; keep 90% CL inputs as one-sided
components.

### P1: BG-4 pi0 gamma and eta gamma

Lock the PDG 2026 B0/Bs -> pi0 gamma and eta gamma branching fractions before
writing decay files. These modes have two photons, so a forced sample is
physically meaningful. Run 1k pilots, verify the photon ancestry, then produce
100k per mode after approval and measure BDT/veto-selected yields per design.

### P1: BG-5 K* gamma, phi gamma, rho gamma and partially reconstructed

Do not count a forced one-photon K* gamma or phi gamma sample as a gamma gamma
background. Use BG-1 to select candidates with a radiative-vector parent and a
second photon from the same event. Define K pi gamma / K K gamma control
regions and a gamma gamma sideband. Add a broad or partially reconstructed
template, not a peak under the signal. Check double counting against the
inclusive Zbb component.

### P1: BG-8 replace the response hypothesis

`gg_detector_response.py` gives a same-chunk analytic closure, and the E5
response nuisance is explicitly hypothesis-only. Generate or re-Delphes one
named alternative on the same events, measure the energy scale, core width and
tail shape, and replace the 0.1% scale / 10% resolution priors with measured
values or keep them as a named scenario.

### P2: BG-6 charm, light-flavour, conversions, mis-ID and non-Z

Measure the light-flavour fake rate and veto efficiency separately for Zbb,
Zcc, Zss and Zud in control regions. Add a named conversion/neutral-hadron
mis-ID scenario. Estimate ISR/FSR and e+e- -> gamma gamma in the fit window
from generator truth or a dedicated sample.

### P1: BG-9 explicit `gg_ft_B_other` tag scenario — **measured, historical projection**

`gg_flavour_tag_background.py` attaches both tag scores to all 6,188 frozen
Stage-1 files and measures the threshold efficiency on all inclusive
candidates; `gg_btag_reach.py` scales the frozen yields and reruns the E5
Fisher model. At `gg_ft_B_other > 0.5`, BDT > 0.9999 keeps 95.8% of Zbb,
2.33% of Zcc, 0/87 Zss and 0/771 Zud, while keeping 94.3% of B⁰ and 94.1%
of Bₛ signal. The zero survivors are replaced by 3/n upper bounds in the
projection. At nominal this changes \(Z(B^0)\) 0.98→5.21 and the
statistical-plus-fragmentation \(\sigma(r_\lambda)\) 59.2%→12.0%; at `best`
5.89→35.05 and 9.8%→4.9%. This is a yield-scaled frozen-template scenario:
no shape change, no data/MC scale factor, no tag–veto correlation and no
new fit. It is retained as a calibration projection; the current frozen
reference is the all-flavour BDT, not this tag-only scaling.

### P0: BG-7 integrate into the simultaneous fit

Inputs: `docs/data/gg_simultaneous_fit_20261212.json` plus BG-1/BG-3. Recover
the frozen closure first; add neutral feed-down, radiative/partially
reconstructed, then charm/light/mis-ID. Add control-region constraints and
correlations. Keep measured branching fractions and upper limits separate. Run
bias, coverage and closure toys. A nuisance-enabled 5 sigma is never quoted as
the frozen baseline.

## 4. Normalisation and control regions

Use
`N_i = 2 N_Z B(Z->bb) f_h B(h->X_i) prod_j B(daughter_j->final_j) epsilon_i`,
with `epsilon_i` the unique generated-event acceptance after candidate
construction, BDT and veto, and the denominator recorded. A 90% CL input
produces an upper-limit yield, never a central measured yield. A forced decay
count is not an inclusive Z -> bb yield.

Control regions:

- gamma gamma mass sidebands 4.0--4.6 and 6.0--6.5 GeV;
- separate B0 and Bs windows, using the other as a cross-feed check;
- K pi gamma / K K gamma sidebands for radiative-vector and partially
  reconstructed fakes;
- light-flavour-enriched sidebands selected by the same BDT, never by truth.

## 5. Execution gates

1. **Inventory gate:** rerun `gg_background_plan.py` and confirm the file
   counts; no production from a stale inventory.
2. **Pilot gate:** 1k MVA pilot closes the score against the frozen model on
   common signal candidates.
3. **Normalisation gate:** every component has a denominator, a BF source and
   an efficiency; limits and measurements are separate.
4. **Closure gate:** component sums close to the frozen background before any
   fit is refitted.
5. **Fit gate:** frozen closure recovered with all new components disabled;
   each group added separately; toy failures reported.
6. **Response gate:** no detector-systematics claim without a regenerated
   same-event alternative.

## 6. Prepared commands

The inventory is refreshed with:

```bash
myenv/bin/python studies/calo_designs/gg_background_plan.py \
  --out docs/data/gg_background_plan_20261212.json
```

The 1k MVA pilot is prepared and validated with `plan`; it is **not executed**:

```bash
myenv/bin/python scripts/fccstudy.py config/studies/b2gammagamma_v5_mva_pilot.yaml plan
myenv/bin/python scripts/fccstudy.py config/studies/b2gammagamma_v5_mva_pilot.yaml stage0 prepare
myenv/bin/python scripts/fccstudy.py config/studies/b2gammagamma_v5_mva_pilot.yaml stage1 prepare
```

The five missing 100k Stage-0 modes are generated only after PI approval:

```bash
myenv/bin/python scripts/fccstudy.py config/studies/b2gammagamma_v5_calo_100k.yaml \
  stage0 prepare --samples bs2pi0pi0,bd2pi0eta,bs2pi0eta,bd2etaeta,bs2etaeta
```

## 7. PI decisions

1. Approve the 1k MVA pilot execution.
2. Approve or reject the five missing 100k neutral Stage-0 samples.
3. Approve the truth-labelled inclusive Zbb decomposition as the primary
   method for radiative/partially reconstructed backgrounds.
4. Require a measured light-flavour veto and mis-ID scenario before a
   publication-level background model.
5. Authorize one regenerated detector alternative before a
   detector-systematics claim.
