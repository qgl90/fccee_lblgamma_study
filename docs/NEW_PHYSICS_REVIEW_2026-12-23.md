# Radiative b decays: what they say about new physics, and what precision is useful

2026-12-23. For the PI. Literature review; no code, config or frozen output was changed.

**How to read it.** Numbers with a tag like [SCET] were read in the source listed in section 8. Text marked *Own* is my arithmetic, not a published result. Section 7 lists what I could not verify.

## 1. Summary

- **Bs→φγ is the right flagship.** It is the Bs version of the B0→K*0(K_Sπ⁰)γ measurement, with a charged-track vertex and one more observable: A_ΔΓ, which needs no flavour tag. S gives the imaginary part of C7′/C7 and A_ΔΓ the real part.
- **A Tera-Z projection already exists.** CEPC expects total errors of 0.014 on S, 0.011 on C and 0.044 on A_ΔΓ [CEPC-φγ]. LHCb expects 0.025 on S with 300 fb⁻¹. Our added value must be decay-time resolution, a calorimeter comparison, exclusive backgrounds and the combination with K_Sπ⁰γ.
- **The combination is the strong case.** B0→K_Sπ⁰γ measures a mix of the same two numbers, rotated by 2β. *Own:* with σ(S) = 0.015 there and 0.014 in φγ, the real part is known to 0.025 in A_ΔΓ units, better than the direct CEPC value of 0.044 and without needing Γs or ΔΓs.
- **B→γγ is not a precision test of the SM rate.** The SM values are 1.35 (+1.24 −0.75)×10⁻⁸ for B0 and 2.96 (+1.80 −1.61)×10⁻⁷ for Bs [SCET]. The B0 target should also be quoted at the lower edge, **6.1×10⁻⁹**. The central values may have moved up since (section 4.5).
- **α_γ in Λb→Λγ** depends on C7′/C7 only quadratically. Our σ = 0.0042 corresponds to |C7′/C7| ≈ 0.05. It is a baryonic cross-check, not the strongest limit.
- **μμγ is limited by rate:** about 54 Bs decays produced in q² = 2–6 GeV² for 6×10¹² Z (*own*).

## 2. Conventions

| Quantity | Definition | Source |
|---|---|---|
| Time-dependent asymmetry | [Γ(B̄) − Γ(B)] / sum = [S sin Δm t − C cos Δm t] / [cosh(ΔΓt/2) − A_ΔΓ sinh(ΔΓt/2)] | [B2Book] Eq. 232, [MXZ] Eq. 5 (H = A_ΔΓ) |
| Belle "A" | A = −C | [B2Book] Eq. 232 against Eq. 340 |
| **γγ paper** | denominator is cosh **+** A_ΔΓ sinh: **opposite sign of A_ΔΓ**. Its direct CP is B minus B̄ | [SCET] Eqs. 145, 152 |
| α_γ | (γ_L − γ_R)/(γ_L + γ_R): +1 for Λb, −1 for anti-Λb in the SM | [LHCb-αγ] Eq. 1 |
| Λb angle | dΓ ∝ 1 − α_γ α_Λ cos θ_p; θ_p between the proton and minus the Λb momentum, in the Λ rest frame | [LHCb-αγ] Eq. 2 |
| C7′ | right-handed photon coefficient; (m_s/m_b) C7 in the SM. C7eff(4.8 GeV) = −0.2915 | [PS] section 2.1 |

## 3. Flagship: time-dependent Bs→φγ

### 3.1 The decay rate

LHCb and CEPC use the same form ([LHCb-φγ] Eq. 1, [CEPC-φγ] Eq. 4.1):

    P(t) ∝ exp(−Γs t) { cosh(ΔΓs t/2) − A_ΔΓ sinh(ΔΓs t/2) + ζ C cos(Δms t) − ζ S sin(Δms t) }

- ζ = +1 for an initial Bs and −1 for an initial anti-Bs. ΔΓs and Δms are positive.
- **Untagged** (equal Bs and anti-Bs): the C and S terms cancel. Only A_ΔΓ is left ([CEPC-φγ] Eq. 4.5, [PS] Eq. 25). This works because ΔΓs is not small; for B0 the A_ΔΓ term can be neglected [PS].
- **Tagged:** S and C are multiplied by (1 − 2ω) and by exp(−(Δms σ_t)²/2).

### 3.2 Link to C7 and C7′

With tan χ = |C7′/C7|, weak phases φ7 and φ7′, strong phases δ7 and δ7′, and new mixing phases φ^Δ ([PS] Eqs. 27–33):

| Observable | Formula (common factor cos(δ7 − δ7′)) | *Own:* small-r limit, r = C7′/C7 |
|---|---|---|
| S(φγ) | sin 2χ · sin(φ7 + φ7′ − φs^Δ) | 2 Im r |
| A_ΔΓ(φγ) | sin 2χ · cos(φ7 + φ7′ − φs^Δ) | 2 Re r |
| S(K_Sπ⁰γ) | sin 2χ · sin(φ7 + φ7′ − 2β − φd^Δ − 2\|βs\|) | 2\|r\| sin(arg r − 2β) |
| A_T(2), A_T(Im) in K*ee at q²→0 | sin 2χ · cos and sin(φ7 − φ7′) | same size, other phase combination |
| α_γ (Λb) | (1 − \|r\|²)/(1 + \|r\|²) [LHCb-αγ, HK] | 1 − 2\|r\|² |

The last column assumes C7 real, no new mixing phase, and no strong-phase difference.

- **C** needs two amplitudes with different weak and strong phases. It tests new phases in C7, not right-handed currents ([MXZ] Eq. 18 and text).
- **Closure relation (*own*, from the formulas above, neglecting 2|βs|):**

      S(K_Sπ⁰γ) = cos 2β · S(φγ) − sin 2β · A_ΔΓ(φγ)

  Check with SM numbers: −0.71 × 0.031 = −0.022, against the published −0.023. The signs are consistent.
- **What this gives.** Three measurements for two unknowns, |r| and its phase. S(φγ) and A_ΔΓ fix both. K_Sπ⁰γ then tests the hadronic assumptions or a new mixing phase. K*ee separates φ7 from φ7′.

### 3.3 Standard Model values and the charm loop

| | S | C | A_ΔΓ |
|---|---|---|---|
| [MXZ] Eqs. 17–18 | 0 ± 0.002 | 0.005 ± 0.005 | 0.047 ± 0.025 (+0.015) |
| [PS] Table 2 | – | – | 0.031 ± 0.021 |

- **Why S is so small:** the mixing and decay phases cancel, so S needs the suppressed up-quark amplitude [MXZ].
- **Charm-loop contribution to the right-handed amplitude, ΔC7′:** (0.13 ± 0.20)×10⁻² for K*γ, and (0.42 ± 0.29)×10⁻² with phase 106° ± 15° for φγ. A third calculation finds about 0 ([PS] Eqs. 17–19).
- **Effect:** without charm loops A_ΔΓ would be 0.041, not 0.047 [MXZ]. The shift is small because the strong phase is close to 90°.
- **The two papers treat this differently.** [PS] assigns ±0.4×10⁻² to both the real and imaginary parts of ΔC7′. *Own:* that is ±0.027 on S or A_ΔΓ, much larger than the ±0.002 quoted for S. **A total error far below 0.01 on S helps only if theory settles this.**

### 3.4 Measurements and projections

| | S | C | A_ΔΓ |
|---|---|---|---|
| LHCb, 3 fb⁻¹ [LHCb-φγ] | 0.43 ± 0.30 ± 0.11 | 0.11 ± 0.29 ± 0.11 | −0.67 (+0.37 −0.41) ± 0.17 |
| LHCb, early 2030s | 0.062 [ESPPU] | – | 0.07 stat., 50 fb⁻¹ [LHCb-U2] |
| LHCb, 300 fb⁻¹ | 0.025 [ESPPU] | – | 0.02 stat. [LHCb-U2] |
| **CEPC, 4.1×10¹² Z** [CEPC-φγ] | 0.010 ± 0.010 | 0.009 ± 0.008 | 0.021 ± 0.040 |

| Input | LHCb, 3 fb⁻¹ | CEPC |
|---|---|---|
| Signal yield | about 5,110 | 2.1×10⁶ produced, **943,000 selected** (45%) |
| Background | subtracted with weights | 68,000 (93% purity), from 10⁹ simulated Z→qq̄ with weights 2,300–3,250 |
| Tagging | ε_tag 74.5%, power (4.99 ± 0.14)% | ε_tag 72.1%, ω 21.4%, power 23.6% |
| Decay-time resolution | 70 fs average, set by the photon momentum | 76 fs effective, from full simulation |
| Mass resolution | – | 98 MeV; ECAL 17%/√E ⊕ 1% |

LHCb agrees with the SM within 1.3, 0.3 and 1.7σ for S, C and A_ΔΓ. I found no update with later data.

**CEPC systematic errors (Table 6)**

| Source | A_ΔΓ | C | S |
|---|---|---|---|
| Γs / ΔΓs | 0.0201 / 0.0265 | 0.0002 / 0.0001 | 0.0002 / 0.0004 |
| Δms | – | 0.0035 | 0.0007 |
| Time acceptance | 0.0105 | 0.0002 | 0.0008 |
| Time resolution | 0.0027 | 0.0015 | **0.0080** |
| Mistag (0.4% relative) | – | 0.0005 | 0.0016 |
| Background shape | 0.0172 | 0.0070 | 0.0054 |

- The study assumes the LHCb central values as truth (S = 0.43, A_ΔΓ = −0.67), not the SM.
- It also assumes future CEPC errors on Γs and ΔΓs: 0.00072 and 0.0024 ps⁻¹. Today's are 0.0024 and 0.0035 ps⁻¹.
- **Reach on C7′ (read by eye from its Fig. 20):** at 1σ, |Re C7′(NP)| below about 0.009 and |Im C7′(NP)| below about 0.003. *Own:* about 3% and 1% of |C7|.

### 3.5 What our study can add

*Own* calculation: a signal-plus-background Fisher estimate with the CEPC efficiency, acceptance, tagging and background shape. It reproduces their statistical errors roughly: 0.022 on A_ΔΓ (theirs 0.021), 0.008 on S and C (theirs 0.010 and 0.009).

| 6×10¹² Z, 45% efficiency, SM truth | σ_t = 20 fs | 30 fs | 50 fs | 76 fs | 100 fs |
|---|---|---|---|---|---|
| Oscillation amplitude kept | 0.94 | 0.87 | 0.67 | 0.40 | 0.21 |
| σ(S), statistical | 0.0027 | 0.0029 | 0.0038 | 0.0063 | 0.012 |
| σ(A_ΔΓ), statistical | 0.017 | 0.017 | 0.017 | 0.017 | 0.017 |

1. **Decay-time resolution matters most for S.** Going from 76 to 50 fs is worth a factor 2.7 in luminosity.
2. **Is it the vertex or the photon?** *Own, rough:* with half the momentum in a 20 GeV photon, 17%/√E gives about 2% on the momentum, so 30 fs at t = 1.5 ps. The other 70 fs would come from the φ→K⁺K⁻ vertex, where the kaons are nearly parallel. A better calorimeter alone would then give only 76 → 70 fs. The Bs→φγ pilot measured this (`docs/PHIGAMMA_DECAY_TIME_2026-12-23.md`): 82 fs from the vertex and 5 fs from the momentum with our card. Using the B flight direction as a constraint brings the total to 29 fs.
3. **A calorimeter comparison.** CEPC used one design. Resolution also decides the separation from B0→φγ (87 MeV below), B0→K*γ with a misidentified pion, and B→φπ⁰ with merged photons. CEPC expects these at 0.1% but shows no separate yields.
4. **Background shape** is a leading systematic for C and A_ΔΓ. Dedicated exclusive samples would test it better than weights of about 3,000.
5. **A_ΔΓ at the SM point.** *Own:* near A_ΔΓ = 0 the ΔΓs error matters much less. With the CEPC Γs and ΔΓs errors as constraints, σ falls from 0.040 (at −0.67) to 0.027 (at the SM). With today's errors it is 0.063. **Γs from a control channel on the same data is therefore essential.**
6. **The combination with K_Sπ⁰γ** was not done by CEPC.

**Proposed targets:** σ(S) ≤ 0.01 and σ(C) ≤ 0.01 in total, σ(A_ΔΓ) ≤ 0.03 directly and ≤ 0.025 with K_Sπ⁰γ, σ_t ≤ 50 fs.

### 3.6 Inputs for the fit

| Input | Value | Source |
|---|---|---|
| Δms | 17.766 ± 0.006 ps⁻¹ | [HFLAV], [PDG] 2026 |
| ΔΓs | +0.0783 ± 0.0035 ps⁻¹ | [HFLAV], [PDG] 2026 |
| Γs | 0.6600 ± 0.0024 ps⁻¹; correlation with ΔΓs −0.09 | [HFLAV] |
| φs (b→cc̄s) | −0.053 ± 0.013 rad; J/ψφ only −0.061 ± 0.014 | [HFLAV] |
| −2βs, SM fit | −0.0377 ± 0.0006 rad | quoted by [HFLAV] |
| sin 2β | 0.710 ± 0.011 | [PDG] 2026 |
| B(Bs→φγ) | (3.4 ± 0.4)×10⁻⁵; SM (4.31 ± 0.86)×10⁻⁵ | [PDG]; [PS] Table 2 |
| B(φ→K⁺K⁻) | (50.1 ± 0.6)%; CEPC used 49.1% | [PDG] 2026 |

- *Own:* 3.1×10⁶ produced φ(K⁺K⁻)γ decays for 6×10¹² Z with f_s = 0.10.
- **φs is not an extra phase to add in the SM.** The Bs mixing phase cancels the decay phase in b→sγ, which is why S ≈ 0. Only a new-physics mixing phase φs^Δ enters the [PS] formulas. *Own:* today's φs allows a shift of about −0.015 ± 0.013 from the SM, which moves S by less than 0.001 when r is SM-like.

### 3.7 The B0 partner modes at Belle II

| | S(K_Sπ⁰γ) | S(ρ⁰γ) |
|---|---|---|
| SM | −0.023 ± 0.015 [PS]; −0.022 ± 0.015 (+0 −0.01) [BZ] | about 0; b→d transition [B2Book, section 9.2] |
| Latest | Belle II 0.00 (+0.27 −0.26) ± 0.03, C = 0.10 ± 0.13 ± 0.04 [B2-KSπ⁰γ]; PDG average −0.08 ± 0.17 | Belle −0.83 ± 0.65 ± 0.18, quoted in [B2Book] Table 5. No Belle II result found |
| 5 ab⁻¹, [B2Book] | 0.090 (Table 62), 0.10 (Table 97), 0.11 (Table 5) | 0.19 (Table 62), 0.23 (Table 5) |
| 50 ab⁻¹, [B2Book] | 0.030, 0.031, 0.035 (same tables) | 0.064, 0.07 |
| 5 / 50 ab⁻¹, [Snowmass] stat. ± syst. | 0.14 ± 0.01 / 0.04 ± 0.01 | 0.21 ± 0.06 / 0.066 ± 0.024 |

- The later K_Sπ⁰γ projections are weaker than the 2018 book. Use **0.04** as the Belle II benchmark.
- **FCC-ee adds something at** σ(S) ≤ 0.015, the present theory error. *Own:* 3.5×10⁶ produced K_S(π⁺π⁻)π⁰γ decays; with 5% efficiency, 23.6% tagging power and no background, σ(S) ≈ 0.008.

## 4. Other modes

### 4.1 Λb→Λγ

| | |
|---|---|
| Tests | \|C7′/C7\|, with no meson mixing and different hadronic effects |
| SM | α_γ ≈ 1, percent-level corrections [LHCb-αγ]; BF 1.22 (+0.66 −0.67)×10⁻⁵ [Λb-SCET] Eq. 88 |
| Best measurement | α_γ = 0.82 (+0.17 −0.26)(+0.04 −0.13), 6 fb⁻¹ [LHCb-αγ]; BF (7.1 ± 1.5 ± 0.6 ± 0.7)×10⁻⁶ [LHCb-Λb] |
| Projections | LHCb σ(α_γ) 0.097 early 2030s, 0.038 at 300 fb⁻¹ [ESPPU]. Belle II: no Λb |
| FCC-ee adds something at | σ(α_γ) ≤ 0.01; competitive on C7′ only near 0.002 |

*Own:* the |C7′/C7| that shifts α_γ by 1σ is 0.14 for σ = 0.038, 0.07 for 0.01, **0.046 for our 0.0042**, and 0.03 for 0.002.

- **α_Λ matters as much as statistics.** LHCb uses 0.754 ± 0.004. *Own:* this gives about 0.004 on α_γ, equal to our statistical error.
- **New observable for our plan.** Λb from Z decays are polarised, so the photon direction also measures the helicity: A_γ = −(P/2)(1 − r²)/(1 + r²) [HK]. OPAL found P = −0.56 (+0.20 −0.13) ± 0.09, quoted in [HK]; a recent FCC-ee study uses −0.45 [Λμμ-FCC]. Our toys should check that the polarisation does not bias cos θ_p.

### 4.2 B0→K*0γ and Bs→K̄*0γ (Kπ final state)

| | B0→K*0γ | Bs→K̄*0γ |
|---|---|---|
| Tests | rate: \|C7\|² + \|C7′\|²; A_CP: Im C7 | b→d dipole, \|V_td/V_ts\| |
| SM | BF (3.48 ± 0.81)×10⁻⁵, A_CP 0.003 ± 0.001 [PS] | R(Bs/B0) = (3.9 ± 0.7)×10⁻², in [LHCb-Kπγ] |
| Best measurement | BF (4.21 ± 0.24)×10⁻⁵ [PDG]; A_CP (−3.3 ± 2.3 ± 0.4)% [B2-K*γ] | R = (3.7 ± 1.2 ± 0.4)×10⁻², 3.5σ [LHCb-Kπγ] |
| Belle II | A_CP 0.21%, 50 ab⁻¹ [B2Book] | BF 15%, 5 ab⁻¹ at the Υ(5S) [B2Book] |
| FCC-ee adds something at | A_CP ≤ 0.1% | R to 5%, already below the 18% theory error |

The B0 rate cannot reveal new physics: theory is four times less precise than experiment.

### 4.3 B0→φγ

Limit < 1.0×10⁻⁷ at 90% CL [Belle-φγ]. The SM estimate moved from about 10⁻¹¹ [LSW] to 4.0 (+1.7 −1.5)×10⁻⁹, almost all from ω–φ mixing [φγ-SCET]. A rate well above 10⁻⁸ would be new physics. *Own:* about 1,400 produced φ(K⁺K⁻)γ decays, under a Bs peak 2,000 times larger.

### 4.4 Bs, B0→μ⁺μ⁻γ

| q² (GeV²) | Sensitive to | SM BF(Bs) | SM BF(B0) | *Own:* produced, Bs / B0 |
|---|---|---|---|---|
| 4m_μ²–6 | C7; about 70% is the φ for Bs | 12.4 (+3.8 −1.9)×10⁻⁹ | 1.84 (+1.82 −0.72)×10⁻¹⁰ | 2,250 / 136 |
| **2–6** | C7–C9 interference | 3.0 (+2.5 −1.4)×10⁻¹⁰ | 1.29×10⁻¹¹ | **54** / 10 |
| > 17.6 (4.2 GeV) | C9, C10 | 5.3 ± 1.7 **or** 1.22 ± 0.14 ×10⁻¹⁰ | not found | 96 or 22 / – |

Low q²: [BBW] Table 3, Eqs. 5.1–5.2, valid only up to 6 GeV². High q²: 5.3 is lattice QCD [LQCD] Table VI, 1.22 is [GNSV] Eq. 3.

- **High-q² predictions differ by a factor of about 4.** A rate to 20–30% would choose between them.
- **Limits, 95% CL [LHCb-μμγ]:** 4.2×10⁻⁸ (m_μμ < 1.70 GeV), 7.7×10⁻⁸ (1.70–2.88), 4.2×10⁻⁸ (> 3.92). No Belle II projection found.
- **Link to the b→sℓℓ anomalies:** fits prefer δC9 = −0.69 ± 0.12, at 5.2σ with 10% hadronic corrections and 2.3σ with larger ones [HMN]. This mode stays below 3σ on such a shift even at LHCb with 300 fb⁻¹ [GNSV].

### 4.5 Bs, B0→γγ

**Our SM values** are both from Eq. 159 of Shen, Wang, Wei, JHEP 12 (2020) 169 [SCET]. They match `gg_sm_reach.py`.

| Prediction | B0 (10⁻⁸) | Bs (10⁻⁷) | λ_B input, B0 / Bs (MeV) |
|---|---|---|---|
| [BB] 2002 | 3.11 | 12.3 | 350 / 350 |
| **[SCET] 2020, our values** | **1.352 (+1.242 −0.745)** | **2.964 (+1.800 −1.614)** | 350 ± 150 / 400 ± 150 |
| [SCET-2] 2023 | figure only | figure only | **275 ± 75 / 325 ± 75** |
| Quoted by [CEPC-WP] Eq. 4.5 | 1.9 (+1.1 −1.0) | 3.8 (+1.9 −2.1) | not stated |

- **The uncertainty is +92% −55% (B0) and +61% −54% (Bs).** For B0: λ_B +1.09 −0.44, distribution shape ±0.5, scale ±0.24 (10⁻⁸).
- **1.9 and 3.8 are not printed in the papers CEPC cites.** They probably follow from the lower λ_B, but I could not confirm it. Ask the authors before changing the reference.

| | B0→γγ | Bs→γγ |
|---|---|---|
| Best measurement | 3.7 (+2.2 −1.8) ± 0.5 ×10⁻⁸, 2.5σ; < 6.4×10⁻⁸ at 90% CL [B2-γγ] | < 3.1×10⁻⁶ at 90% CL [Belle-Bs] |
| Belle II | 9.6% at 50 ab⁻¹, **assuming BF = 3.1×10⁻⁸** [B2Book] Table 63 | 23% with 5 ab⁻¹ at the Υ(5S), for an older, larger SM rate |
| Direct CP in the SM | +13% and +36% for the two polarisations [SCET] | −0.6% and −1.9% [SCET] |

- *Own:* with the same absolute error, Belle II reaches 22% at BF = 1.35×10⁻⁸, about 4.5σ. FCC-ee may not be first for B0; Bs is where it is clearly unique.
- **New physics through C7** is already limited by B→X_sγ; this covers two-Higgs-doublet models and supersymmetry with R-parity [B2Book section 9.3.1; RPV].
- **New physics through four-fermion operators** such as b→sττ is not limited that way. It could change the Bs rate by up to about 2 and give a large CP asymmetry [B2Book; BH].
- **FCC-ee adds something at:** B0 rate at 5σ for 6.1×10⁻⁹, then 10% (this measures λ_B); Bs/B0 ratio to 5–10%, the theory error [SCET]; A_CP(B0) to about 5% (*own*, statistics only, 50% efficiency).

## 5. How the modes combine, and what our study needs

| | C7 | Re C7′ | Im C7′ | C9, C10 | Four-fermion | Main theory limit |
|---|---|---|---|---|---|---|
| Bs→φγ | C (phase) | **A_ΔΓ** | **S** | – | – | charm loop |
| B0→K_Sπ⁰γ | – | **S** (× sin 2β) | S (× cos 2β) | – | – | charm loop |
| Λb→Λγ | – | size only | size only | – | – | α_Λ |
| K*γ rate, A_CP | yes | – | – | – | – | form factor |
| μμγ | low q² | weak | weak | **yes** | – | λ_B, form factors |
| γγ | yes | weak | weak | – | **yes** | λ_B |

**The limit to beat:** K*ee gives Re = 0.05 ± 0.05 and Im = 0.01 ± 0.05 for the right/left amplitude ratio [LHCb-K*ee]. LHCb expects 0.016 on A_T(2) at 300 fb⁻¹ [ESPPU], about 0.008 on Re r (*own*). S(φγ) to 0.01 gives 0.005 on Im r.

| Mode | Target | Needs |
|---|---|---|
| **Bs→φγ** | section 3.5 | σ_t ≤ 50 fs, tagging, Γs control channel, exclusive backgrounds |
| **B0→K_Sπ⁰γ** | σ(S) ≤ 0.015 | K_S vertex, soft π⁰, tagging |
| B0→γγ | 5σ at 1.35×10⁻⁸ **and** 6.1×10⁻⁹ | π⁰π⁰ rejection, mass resolution; tagging for A_CP |
| Bs→γγ | ratio to B0 at 5–10% | separation of the two peaks |
| Λb→Λγ | σ(α_γ) ≤ 0.004, α_Λ listed separately | polarised photon asymmetry |
| μμγ | first observation per q² bin | soft photon: 1.04 GeV in the Bs frame at q² = 17.6 GeV² (*own*) |

**μμγ bins:** 4m_μ² to 2.89 GeV² with and without the φ window; 2–6 (Bs) or 1–6 (B0); above 17.6. Avoid 6–15 GeV², where charmonium dominates.

## 6. Disagreements with repository inputs

| Where | Repo | Source | Suggested action |
|---|---|---|---|
| `gg_b0_bs_theory_20261211.json`, 2022 paper | rates change insignificantly | true at fixed λ_B, but the paper also lowers λ_B [SCET-2] | add a second named SM set once confirmed |
| `radiative_bf_reference.json`, S(K*γ) | Belle 2005, −0.79 | replaced in 2006 by −0.32 (+0.36 −0.33) ± 0.05; PDG average −0.08 ± 0.17 | update |
| same, a_d and a_s | "Eq. (160)" | Eq. (144) of [SCET] | correct the label |
| same, Bs→K*γ | assumed 1.5×10⁻⁶, "not measured" | LHCb R × 4.21×10⁻⁵ = 1.56×10⁻⁶ (*own*) | keep the value, cite LHCb |
| project review, μμγ bins | 1–6 and 9–15 GeV² for Bs | 1.0 is on the φ peak [BBW]; 9–15 is charmonium | use the bins above |
| project review, B0→π⁰π⁰ | 1.43×10⁻⁶ | 1.46×10⁻⁶ in our JSON and [PDG] 2026 | none: 1.43 is the four-photon rate, 1.46 × B(π⁰→γγ)² |
| Belle II γγ projection | – | 9.6% holds only for 3.1×10⁻⁸ | rescale before comparing |
| Λb→Λγ BF | 7.1×10⁻⁶, measured | SM 1.22×10⁻⁵ | decide which one "SM expectation" means here |

- **f(Λb):** the FCC yield table (80×10⁹ Λb for 370×10⁹ B0 [FCC-FSR]) implies 0.088 (*own*), which supports 0.084 over 0.10.
- **In agreement with PDG 2026:** the B0 and Bs branching fractions and limits I compared in `radiative_bf_reference.json`, including γγ, K*γ, φγ and π⁰π⁰.

## 7. Not verified

- The numerical rates of the 2023 γγ paper (its supplement was not read) and the origin of 1.9 and 3.8.
- FCC-ee projections for B→γγ, μμγ, Λb→Λγ or K_Sπ⁰γ: none found in a limited search. The same applies to newer LHCb φγ or α_γ results and a Belle II S(ρ⁰γ).
- The CEPC C7′ limits are read by eye from a figure. That paper quotes the statistical error on C as 0.009 in one place and 0.010 in another.
- The model statements for two-Higgs-doublet and supersymmetry are taken from [B2Book] and [RPV], not from the original papers.
- The Fisher estimates in section 3.5 are quick calculations, not toys, and have no systematic errors beyond Γs and ΔΓs.
- *Own* yields use N_Z = 6×10¹², B(Z→bb̄) = 0.1512, f_d = 0.408, f_s = 0.10, and count produced decays before efficiency.

## 8. Sources

The listed parts were read; papers were not read in full.

| Tag | Reference | Read |
|---|---|---|
| B2Book | [1808.10567](https://arxiv.org/abs/1808.10567), arXiv version | Tables 5, 61–63, 95–97; sections 9.2, 9.3, 10.5 |
| Snowmass | [2207.06307](https://arxiv.org/abs/2207.06307) | Table 1 |
| ESPPU | [2503.24346](https://arxiv.org/abs/2503.24346) | Tables 1–3 |
| LHCb-U2 | [1808.08865](https://arxiv.org/abs/1808.08865) | section 7.4 |
| **CEPC-φγ** | [2512.23992](https://arxiv.org/abs/2512.23992) | detector, samples, selection, section 4, Tables 2–6, Fig. 20 |
| LHCb-φγ | [1905.06284](https://arxiv.org/abs/1905.06284) | Eq. 1, tagging, resolution, results |
| MXZ | [0802.0876](https://arxiv.org/abs/0802.0876) | Eqs. 2–18, appendix |
| PS | [1608.02556](https://arxiv.org/abs/1608.02556) | sections 2.1–2.4, Table 2, Eqs. 17–40 |
| BZ | [hep-ph/0609037](https://arxiv.org/abs/hep-ph/0609037) | abstract, Eq. 1 |
| B2-KSπ⁰γ | [2407.09139](https://arxiv.org/abs/2407.09139) | abstract, introduction, results |
| Belle 2006 | [hep-ex/0608017](https://arxiv.org/abs/hep-ex/0608017) | abstract |
| HFLAV | [PDG 2026 averages](https://hflav-eos.web.cern.ch/hflav-eos/osc/PDG_2026/) | Bs lifetime, ΔΓs, Δms, φs |
| PDG | 2026 listings: [B0](https://pdg.lbl.gov/2026/listings/rpp2026-list-B-zero.pdf), [Bs](https://pdg.lbl.gov/2026/listings/rpp2026-list-Bs-zero.pdf), [φ](https://pdg.lbl.gov/2026/listings/rpp2026-list-phi-1020.pdf) | modes and parameters named above |
| SCET | [2009.02723](https://arxiv.org/abs/2009.02723) | Tables 1–3, Eqs. 143–159 |
| SCET-2 | [2207.02691](https://arxiv.org/abs/2207.02691), [PRL 131, 091902](https://doi.org/10.1103/PhysRevLett.131.091902) | numerical sections, both versions |
| BB | [hep-ph/0208202](https://arxiv.org/abs/hep-ph/0208202) | input table, Eqs. 46–53 |
| B2-γγ, Belle-Bs | [2405.19734](https://arxiv.org/abs/2405.19734), [1411.7771](https://arxiv.org/abs/1411.7771) | results; abstract |
| RPV, BH | [hep-ph/0404152](https://arxiv.org/abs/hep-ph/0404152), [1109.1826](https://arxiv.org/abs/1109.1826) | introduction; Eqs. 54–58 |
| CEPC-WP | [2412.19743](https://arxiv.org/abs/2412.19743) | Eq. 4.5 and text |
| FCC-FSR | [2505.00272](https://arxiv.org/abs/2505.00272) | Table 6, K*γ detector study |
| LHCb-αγ, LHCb-Λb | [2111.10194](https://arxiv.org/abs/2111.10194), [1904.06697](https://arxiv.org/abs/1904.06697) | Eqs. 1–2, results; abstract |
| Λb-SCET, HK | [2506.21419](https://arxiv.org/abs/2506.21419), [hep-ph/0108074](https://arxiv.org/abs/hep-ph/0108074) | Eq. 88; section 3, Table 1 |
| Λμμ-FCC | [2510.02225](https://arxiv.org/abs/2510.02225) | abstract, polarisation input |
| LHCb-K*ee | [2010.06011](https://arxiv.org/abs/2010.06011) | results |
| LHCb-Kπγ, B2-K*γ | [2601.03083](https://arxiv.org/abs/2601.03083), [2411.10127](https://arxiv.org/abs/2411.10127) | abstract, introduction; results |
| Belle-φγ, LSW, φγ-SCET | [1603.06546](https://arxiv.org/abs/1603.06546), [hep-ph/0606092](https://arxiv.org/abs/hep-ph/0606092), [2101.01344](https://arxiv.org/abs/2101.01344) | limit; Table I; abstract |
| BBW, LQCD, GNSV | [2008.12494](https://arxiv.org/abs/2008.12494), [2402.03262](https://arxiv.org/abs/2402.03262), [2308.00034](https://arxiv.org/abs/2308.00034) | Table 3, Eqs. 5.1–5.2; Table VI; abstract, Eq. 3 |
| LHCb-μμγ, HMN | [2404.03375](https://arxiv.org/abs/2404.03375), [2508.09986](https://arxiv.org/abs/2508.09986) | limits; fit tables |
