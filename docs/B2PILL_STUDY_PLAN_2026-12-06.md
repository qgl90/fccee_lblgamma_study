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
