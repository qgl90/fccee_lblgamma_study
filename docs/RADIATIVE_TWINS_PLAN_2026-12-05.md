# Radiative twins at FCC-ee: B<sub>s</sub>/B<sup>0</sup>→γγ, B<sub>s</sub>/B<sup>0</sup>→K\*<sup>0</sup>γ, B<sub>s</sub>/B<sup>0</sup>→μμγ — reach, backgrounds, CP precision (plan and review note, 2026-12-05)

Branch `rquaglia/calo-plugin-v5`. This note follows the PI request of 2026-12-05.

## Question

For B→γγ, B→K\*<sup>0</sup>γ and B→μμγ, the study has to establish four things:
- What FCC-ee Tera-Z reaches with respect to the SM expectations and the current results.
- Which backgrounds are problematic.
- How precisely the branching fractions and the CP asymmetries can be measured, assuming 50% flavour tagging.
- How all of this depends on the calorimeter design and on charged-particle identification.

## Inputs (sources in `config/radiative_bf_reference.json`)

- **Current results (PDG 2026)**
  - B(B<sup>0</sup>→γγ) < 6.4e-8 and B(B<sub>s</sub>→γγ) < 3.1e-6, both at 90% CL.
  - B(B<sup>0</sup>→K\*<sup>0</sup>γ) = (4.21 ± 0.24)e-5.
  - B(B<sub>s</sub>→φγ) = (3.4 ± 0.4)e-5.
  - B(B<sup>0</sup>→ρ<sup>0</sup>γ) = (8.0 ± 0.6)e-7.
  - B(B<sup>0</sup>→π<sup>0</sup>π<sup>0</sup>) = (1.46 ± 0.19)e-6.
  - B(B<sup>0</sup>→ηπ<sup>0</sup>) = (4.1 ± 1.7)e-7.
  - B(B<sup>0</sup>→K\*<sup>0</sup>π<sup>0</sup>) = (3.3 ± 0.6)e-6.
  - B(B<sup>0</sup>→ηK\*<sup>0</sup>) = (1.59 ± 0.10)e-5.
  - Mixing: x<sub>d</sub> = 0.7659 ± 0.0032, x<sub>s</sub> = 26.91 ± 0.11.
- **CP results and SM values**
  - Belle A<sub>CP</sub>(B→K\*γ) = 0.015 ± 0.044 ± 0.012.
  - Belle S(K\*<sup>0</sup>γ) = −0.79 +0.63/−0.50 ± 0.10; SM S(K\*<sup>0</sup>γ) = −0.022 ± 0.015 (Ball, Zwicky).
- **Still open**
  - SM B(B<sub>s</sub>/B<sup>0</sup>→γγ) and their CP observables (arXiv:2009.02723, Sec. 6.3, not yet read).
  - The HFLAV A<sub>CP</sub>(K\*<sup>0</sup>γ) average.
  - Any measurement or prediction of B<sub>s</sub>→K&#772;\*<sup>0</sup>γ; a U-spin estimate of ~1.5e-6 is used meanwhile and scanned.
  - f<sub>d</sub> = 0.40 and f<sub>s</sub> = 0.10 are the repository convention.

## Physics constraints that shape the measurement

- **B<sup>0</sup>→K\*<sup>0</sup>(→K<sup>+</sup>π<sup>−</sup>)γ is self-tagging.** The kaon charge gives the b flavour, so its direct A<sub>CP</sub> needs no flavour tagging.
  - Without PID, about 25% of the matched candidates carry the swapped K/π assignment (1k pilot). This flips the tag and dilutes A<sub>CP</sub> by (1 − 2w).
  - With perfect PID (the `pid_ok` flag) the dilution is gone.
  - The same holds for B<sub>s</sub>→K&#772;\*<sup>0</sup>γ.
- **B→γγ has no charged tracks**, so there is no decay vertex and no decay time.
  - Time-integrated, flavour-tagged CP asymmetries are diluted by 1/(1 + x<sup>2</sup>): 0.630 for B<sup>0</sup>, but 0.0014 for B<sub>s</sub>. B<sub>s</sub>→γγ CP asymmetries are therefore out of reach, and only B<sup>0</sup>→γγ keeps a measurable tagged asymmetry.
  - Flavour tagging enters with the effective tagging power ε<sub>eff</sub> = ε(1 − 2ω)<sup>2</sup>. "50% flavour tagging" is taken as ε<sub>eff</sub> = 0.5 and scanned from 0.1 to 0.5. **PI to confirm the interpretation.**
- **Time-dependent S(K\*<sup>0</sup>γ)** (photon polarisation) needs K\*<sup>0</sup>→K<sub>S</sub>π<sup>0</sup> with flavour tagging. This is not in this round.

## Backgrounds

- **Peaking, γγ:** B<sup>0</sup>/B<sub>s</sub>→π<sup>0</sup>π<sup>0</sup>, π<sup>0</sup>η, ηη with merged π<sup>0</sup>/η. Samples exist; the merging rate depends on the design.
- **Peaking, K\*<sup>0</sup>γ:**
  - B<sup>0</sup>→K\*<sup>0</sup>π<sup>0</sup> (merged π<sup>0</sup>);
  - B<sup>0</sup>→ηK\*<sup>0</sup> (one η photon, or merged);
  - B<sub>s</sub>→φγ (K taken as π);
  - B<sup>0</sup>→ρ<sup>0</sup>γ (π taken as K).
  - The last two are removed by perfect PID. Decay files are new, with 1k pilots running.
- **Combinatorial:** inclusive Z→b&#772;b, and later Z→c&#772;c, s&#772;s and Z→q&#772;q with q = u, d.
  - The μμγ loose selection already gives 2.0e-4 fakes per Z→b&#772;b event, so about 1e6 more rejection is needed.
  - The K\*γ selection needs a first measurement; the 1k Zbb pilot shows perfect PID removing ~85% of fakes in 5–6 GeV.

## Plan

1. **Features.** Add Λb-style MVA features (isolation, vertex/flight, pointing, Z-closure, Weaver flavour tagging) to the μμγ, γγ and K\*γ Stage 1 behind a `mva_features` flag, and validate on 1k signal and Zbb (in progress).
2. **One central campaign on Condor.** Z→b&#772;b first, then c&#772;c, s&#772;s and q&#772;q, for all four modes, with the calorimeter designs and the PID flag. Outputs go to EOS. **Needs the PI's go** (cost estimate after step 1).
3. **Per-mode BDTs.** Train simple per-mode XGBoost classifiers as for Λb: signal against physically weighted Z→q&#772;q, event-hash split, frozen model. Choose working points by expected S/√(S+B).
4. **Projections per design and PID scenario.**
   - Expected limit or significance and σ(B) for each mode.
   - σ(A<sub>CP</sub>) for K\*<sup>0</sup>γ (self-tagged, (1 − 2w) dilution without PID).
   - σ(A<sub>CP</sub>) for B<sup>0</sup>→γγ (tagged, ε<sub>eff</sub>, 1/(1 + x<sub>d</sub><sup>2</sup>)).
   - B<sub>s</sub>→γγ: branching fraction only.
5. **Site and deck:** one page per mode with Inputs, Backgrounds, Reach, CP precision and Assumptions.

## Limitations stated up front

- Truth-level calorimeter emulation; perfect PID is a truth-based upper bound.
- No systematics; PHSP or simple decay models.
- Background levels before the BDT are not representative of the final reach.
