# B → π ℓ⁺ℓ⁻ for R(π⁰) lepton-flavour-universality tests: study plan (2026-12-06)

## Question (PI)

Add B0→π0ℓ⁺ℓ⁻ (ℓ = μ, e), in bins of q² = m²(ℓℓ), to the modes, for an R(π0) = B(π0μμ)/B(π0ee)
lepton-universality test at FCC-ee.

## Decisions (PI, 2026-12-06)

- **Samples:**
  - signal B0→π0μμ and B0→π0ee;
  - control B0→J/ψ(ℓℓ)π0, for the double ratio;
  - companion B⁺→π⁺ℓℓ;
  - peaking and partially reconstructed backgrounds.
  All are forced in Z→bb̄ with both charge conjugates.
- **Model:** phase space (PHOTOS PHSP) and the physics model (PHOTOS BTOSLLBALL), generated in parallel.
- **π0 reconstruction:** every type-22 reconstructed neutral, not only the Delphes Photon collection
  (which stops at 2 GeV); resolved γγ pairs in the π0 window plus single-cluster merged π0.
  Per-design calorimeter emulation comes afterwards.
- **Electrons:** Delphes electrons as they are (track resolution ×1.25, no bremsstrahlung because
  Delphes has no material; FSR from PHOTOS). This is flagged as the optimistic limit. A
  truth-level bremsstrahlung and recovery emulation comes later as a named scenario.
- **Reference card:** our IDEA card (central samples).

## References (`config/b2pill_reference.json`)

| quantity | value | source |
|---|---|---|
| B0→π0μμ, 90% CL | < 6.9×10⁻⁸ | BaBar, PRD 88, 032012 (2013), arXiv:1303.6010 (471M BB̄), best limit |
| B0→π0ee, 90% CL | < 8.4×10⁻⁸ | same |
| B0→π0ℓℓ, 90% CL | < 5.3×10⁻⁸ | same |
| B0→π0μμ / π0ee / π0ℓℓ, 90% CL | < 18.4 / 22.7 / 15.4 ×10⁻⁸ | Belle, PRD 78, 011101(R) (2008), arXiv:0804.3656 (657M BB̄; ε = 9.6% μμ, 7.4% ee) |
| B→πℓℓ isospin-averaged, 90% CL | < 5.9×10⁻⁸ (BaBar), < 6.2×10⁻⁸ (Belle) | same papers |
| B⁺→π⁺μμ, measured | (1.83 ± 0.24 ± 0.05)×10⁻⁸ | LHCb, JHEP 10 (2015) 034, arXiv:1509.00414 |
| B⁺→π⁺μμ, SM | (2.04 ± 0.21)×10⁻⁸ | Fermilab/MILC, PRL 115, 152002 (2015), arXiv:1507.01618 |
| B0 / B⁺ rate factor | (τ_B0/τ_B⁺)/2 = 0.463 | same |
| B0→π0μμ, SM (derived here) | ≈ 0.94×10⁻⁸ | 0.463 × 2.04×10⁻⁸ |
| B⁺→π⁺ℓℓ partial SM, 10⁻⁹ | [1,6]: 4.78; [15,22]: 5.05 GeV² | arXiv:1507.01618 Table 4 |

Belle II has no published B0→π0ℓℓ result (search 2026-12-06). B0→π0ℓℓ is not observed.

**Tera-Z scale.**
- N(B0) = 6×10¹² × 0.15 × 2 × 0.4 ≈ 7.2×10¹¹.
- That gives ≈ 6.8×10³ B0→π0ℓℓ decays per lepton flavour before efficiency, against fewer than
  ~10 events in the B-factory data sets.
- At 30–50% efficiency, the statistical precision on R(π0) is ~3% before backgrounds.

## Samples (Stage 0 pilot, `config/studies/b2pill_pilot.yaml`, 1,000 events each, seeds 86101–87801)

| role | samples |
|---|---|
| signal | B0→π0μμ, B0→π0ee (PHSP and BTOSLLBALL); B⁺→π⁺μμ, B⁺→π⁺ee (PHSP and BTOSLLBALL) |
| control | B0→J/ψ(μμ)π0, B0→J/ψ(ee)π0 (SVS, J/ψ→ℓℓ VLL) |
| peaking or partial | B⁺→ρ⁺(π⁺π0)ℓℓ; B0→K0(K0S→π0π0)ℓℓ; B0→K*0(K0S π0)ℓℓ; B0→ω(π0γ)ℓℓ; each with μμ and ee |
| combinatorial | central Z→bb̄ (later Z→cc̄): semileptonic cascades b→cℓν, c→sℓν dominate |

**To check on the pilot:**
- BTOSLLBALL with a pion daughter (the form-factor code has a pion branch; the q² spectrum must
  differ from phase space);
- EvtGen, not Pythia, decaying the forced K0S;
- PHOTOS FSR photons present;
- both charges.

## Reconstruction plan (new Stage 1 builder, named `b2pill_v1`)

1. **Leptons:**
   - opposite-sign pairs from the Delphes Muon or Electron collections;
   - a common vertex fit (VertexFitterSimple, as μμγ);
   - same-hemisphere rule.
2. **π0:**
   - resolved: pairs among all type-22 neutrals in a π0 window, with a mass-constrained energy rescale;
   - merged: a single cluster above a threshold.
   Store both, with the topology flag, the photon energies and the pair mass.
3. **π⁺ (companion):** a charged track, not a lepton, in the dilepton vertex.
4. **B candidate:**
   - m(πℓℓ) in 4.5–6.5 GeV;
   - q² from the dilepton;
   - pointing and flight from the PV;
   - flavour-tagging features as the other modes.
5. **Truth labels after building only:** signal match, lepton and π0 truth, FSR content.
6. **q² bins:**
   - low [0.1, 1.1] (ee threshold region, γ* pole), central [1.1, 6.0], high [15, 22] GeV²;
   - charmonium vetoes J/ψ [8, 11] and ψ(2S) [12.5, 15] GeV²; to be tuned on the pilot for ee
     FSR tails, which are small in Delphes;
   - m(ee) > 0.14 GeV against conversions and π0 Dalitz.
7. **Observable:** the double ratio
   R(π0) = [N(π0μμ)/N(J/ψ(μμ)π0)] / [N(π0ee)/N(J/ψ(ee)π0)] × efficiency ratio, per q² bin.
   It also cancels the π0 efficiency.

## Calorimeter link

π0 reconstruction is the calorimeter-sensitive part:
- the merged/resolved split and the π0 mass resolution;
- the soft-photon cutoff, since π0 photons from B0→π0ℓℓ are often below 2 GeV.

Electrons will depend on bremsstrahlung recovery with the ECAL in a realistic model. Per-design
emulation (v3 table, whole-event clusters) follows once the builder works.

## Limitations

- No bremsstrahlung for electrons in Delphes, so the ee resolution and efficiency are optimistic.
- Combinatorial background from Z→bb̄ needs a BDT, as for the other modes.
- The B0→π0ℓℓ branching fraction is not measured; the SM value is derived from the B⁺ lattice prediction.

## Steps

1. Stage 0 pilot (1k per sample). Validate the chain counts, the charges, and the BTOSLLBALL q² spectrum against PHSP.
2. Stage 1 builder `b2pill_v1`. Validate on the pilot (efficiency per q² bin, π0 topology, mass widths) and on 1k central Z→bb̄ events.
3. PI review, then 100k samples, the Z→bb̄ campaign and a BDT.
4. Calorimeter variants (v3) and the electron bremsstrahlung scenario.

## First rough look (2026-12-07): reconstructable efficiency and expected signal per q² bin

**Script:** `studies/b2pill/truth_acceptance.py`. **Frozen output:** `docs/data/b2pill_truth_acceptance_20261207.json`
and `studies/b2pill/figures/b2pill_truth_acceptance.png`.

**Inputs.** The 1k pilots. No builder and no selection: a decay counts if both leptons are in the
Delphes Muon or Electron collection (MC link), the π⁺ is a track or the π0 photons are reco neutrals
(merged, or resolved with the softer photon above the cutoff), and m(reco) is in 4.9–5.6 GeV.

**Expected yield.** N(B) = 7.2×10¹¹ per species × B_SM, with the B_SM bin fractions from the
BTOSLLBALL sample. Check against the lattice partial rates (B⁺): [1.1, 6] 4.4 against 4.8 ×10⁻⁹,
and [15, 22] 4.2 against 5.1 ×10⁻⁹.

| | B0→π0μμ | B0→π0ee | B⁺→π⁺μμ | B⁺→π⁺ee |
|---|---|---|---|---|
| lepton pair reconstructed | 75% | 75% | 77% | 75% |
| π0 resolved / merged / Dalitz / photon lost | 95 / 2.7 / 1.3 / 1.0% | 95.5 / 2.0 / 1.5 / 1.0% | track 98.6% | 97.5% |
| reconstructable, full q², cutoff 0.1 / 0.2 / 0.5 / 1 / 2 GeV | 67 / 64 / 56 / 44 / 30% | 64 / 62 / 54 / 45 / 30% | 74% | 70% |
| m(reco) width (IQR/1.35) | 49 MeV | 58 MeV | 7 MeV | 10 MeV |

**R statistical precision** (background-free, cutoff 0.2 GeV; N(μμ) / N(ee)):

| q² [GeV²] | B0→π0ℓℓ: R(π0) | B⁺→π⁺ℓℓ: R(π⁺) |
|---|---|---|
| [0.1, 1.1] | 211 / 211, 9.7% | 294 / 382, 7.8% |
| [1.1, 6] | 823 / 864, 4.9% | 2,335 / 2,159, 3.0% |
| [6, 8] | 537 / 401, 6.6% | 1,043 / 999, 4.4% |
| [11, 12.5] | 394 / 476, 6.8% | 969 / 955, 4.6% |
| [15, 22] | 925 / 904, 4.7% | 2,233 / 2,189, 3.0% |
| full | 4,366 / 4,203, 2.2% | 10,884 / 10,326, 1.4% |

**Caveats.**
- These are upper bounds: no vertexing, BDT, charmonium vetoes, or Z→bb̄ and peaking backgrounds.
- The ee numbers are the optimistic limit (no bremsstrahlung in Delphes).
- The per-bin efficiencies carry a 3–7% absolute statistical error (40–210 decays per bin).
- With only the Delphes Photon collection (2 GeV), the π0 efficiency halves (64% → 30%). Using the
  soft reco neutrals is essential.
- f_u = f_d = 0.4 is assumed.

## Flavour tagging and CP observables (2026-12-07, rough)

**B0→π0ℓℓ.**
- The final state is self-conjugate: B0 and B̄0 both decay to it. The production flavour must be tagged.
- Mixing makes the asymmetry time-dependent: A(t) = S sin(Δm t) − C cos(Δm t).
- The decay vertex is the dilepton vertex. The decay time needs the B momentum, π0 included.
- The untagged R(π0) needs no tagging. The CP observables (C, S) and the flavour-split rates do.

**B⁺→π⁺ℓℓ** is self-tagged by the pion charge. Its direct A_CP and the isospin asymmetry
A_I(B0 vs B⁺) need no tagging.

**SM predictions** (Hambrock, Khodjamirian, Rusov, PRD 92, 074020 (2015), arXiv:1506.07760, Table 4;
verified against the PDF; `config/b2pill_reference.json`):

| bin [GeV²] | A_CP(B±→π±ℓℓ) | A_CP(B̄0/B0→π0ℓℓ) | A_I |
|---|---|---|---|
| [0.05, 2] | −0.171 (+0.027 −0.045) | +0.063 ± 0.015 | −0.195 ± 0.034 |
| [2, 4] | −0.156 (+0.027 −0.024) | −0.028 ± 0.010 | −0.020 ± 0.032 |
| [4, 6] | −0.099 (+0.047 −0.025) | −0.028 ± 0.015 | −0.021 (+0.035 −0.053) |
| [6, 8] | −0.091 (+0.093 −0.053) | −0.047 ± 0.023 | −0.021 (+0.060 −0.100) |
| [1, 6] | −0.143 (+0.035 −0.029) | −0.008 ± 0.013 | −0.063 (+0.033 −0.040) |

- **Measured:** A_CP(B±→π±μμ) = −0.11 ± 0.12 ± 0.01 (LHCb, arXiv:1509.00414, q²-integrated).
- **Older prediction:** Krüger and Sehgal (PRD 56, 5452 (1997)), −2 to −6% for B→πee, with old CKM inputs.
- **Not found:** no SM prediction of the mixing-induced S for B0→π0ℓℓ. In b→d transitions the
  u-quark loop (V_ub V_ud*) enters at the same CKM order as the top loop (V_tb V_td*), so S need not vanish.

**Rough Tera-Z sensitivity** (`studies/b2pill/cp_sensitivity.py`, `docs/data/b2pill_cp_sensitivity_20261207.json`):
- **Assumptions:** μμ + ee reconstructable yields; perfect decay-time resolution; no background; x_d = 0.766.
- **Method:** Fisher information gives σ(S) = 1.92/√(N ε_eff) and σ(C) = 1.41/√(N ε_eff).

| q² [GeV²] | N(B0→π0ℓℓ) | σ(S) / σ(C), ε_eff 0.236 | ε_eff 0.5 | N(B⁺→π⁺ℓℓ) | σ(A_CP, B⁺) |
|---|---|---|---|---|---|
| [0.1, 1.1] | 422 | 0.19 / 0.14 | 0.13 / 0.10 | 676 | 0.039 |
| [1.1, 6] | 1,687 | 0.10 / 0.071 | 0.066 / 0.049 | 4,495 | 0.015 |
| [6, 8] | 938 | 0.13 / 0.095 | 0.089 / 0.065 | 2,042 | 0.022 |
| [11, 12.5] | 870 | 0.13 / 0.099 | 0.092 / 0.068 | 1,924 | 0.023 |
| [15, 22] | 1,829 | 0.093 / 0.068 | 0.064 / 0.047 | 4,421 | 0.015 |
| all | 8,569 | 0.043 / 0.031 | 0.029 / 0.022 | 21,209 | 0.0069 |

**Reading.**
- The charged A_CP is the clean CP test. The SM −0.14 in [1, 6] GeV² against σ ≈ 0.015 is about a 10σ
  observation, against the present ±0.12 from LHCb.
- The neutral C and S reach 0.03–0.04 over all q². That is enough for S at the few-percent level, but
  not for the small SM neutral A_CP per bin (|A_CP| ≤ 0.06).
- A_I at low q² (SM −0.20) needs both modes.

**Missing.** Decay-time resolution, mistag calibration, background dilution and the selection
efficiency all reduce these numbers.
