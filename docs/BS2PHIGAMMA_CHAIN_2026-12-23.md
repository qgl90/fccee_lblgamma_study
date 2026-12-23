# PI review 3: Bs→φγ candidate selection

2026-12-23. Status: **for review**. 1,000 events per sample. No existing result changes.

## Question

Can Bs→φγ, φ→K⁺K⁻, be selected without truth and keep the decay-time resolution of the first pilot? What is the background before any BDT?

## Answer

1. **83–84% of generated decays are selected, in every calorimeter design.** Most of the loss is the photon: 8–9% are below 2 GeV or not reconstructed.
2. **The resolution holds:** 29 ± 1 fs for the reference with the flight direction, 85 ± 4 fs with the vertex only. The pilot gave 29 and 83.
3. **Do not cut on flight significance.** A cut at 3, as in the K*γ chain, removes more than half of the decays below 0.5 ps.
4. **The calorimeter also sets the background.** Going from the reference to the best design, the B mass width falls from 83 to 17 MeV.
5. **A BDT is needed:** 14 of 1,000 Z→bb̄ events have a candidate in the B peak with the reference. Bs→φγ with φ→K⁺K⁻ occurs about 3 times per million Z→bb̄.

## Selection

- Opposite-charge pair, both taken as kaons, m(KK) within 30 MeV of the φ, vertex χ² ≤ 25.
- Photon above 2 GeV, in the same hemisphere as the pair. B mass 4.5–6.5 GeV.
- No particle identification and no flight cut. These are loose storage cuts, not yet tuned.

## Signal losses (1,000 generated decays)

| Step | Reference | Kept at this step | CLD | Best |
|---|---|---|---|---|
| Primary vertex found | 976 | 97.6% | 976 | 976 |
| Both kaon tracks | 958 | 98.2% | 958 | 958 |
| Photon above 2 GeV | 875 | 91.3% | 868 | 875 |
| Vertex fit and χ² | 875 | 100% | 868 | 875 |
| φ mass window | 844 | 96.5% | 835 | 843 |
| B mass window | 844 | 100% | 835 | 843 |
| Same hemisphere | **835** | 98.9% | **827** | **834** |

The other designs end at 832–841. Statistical error on each total: about 12 events. This cutflow and the selection chain are separate codes and agree exactly.

## Mass and decay time (selected, truth-matched)

| Design | B mass width (MeV) | σ_t, direction (fs) | Amplitude kept | σ_t, vertex only (fs) | Amplitude kept |
|---|---|---|---|---|---|
| reference (Delphes) | 83 ± 3 | 29 ± 1 | 0.80 ± 0.01 | 85 ± 4 | 0.37 ± 0.02 |
| reference, emulated | 89 ± 4 | 29 ± 1 | 0.81 ± 0.01 | 82 ± 4 | 0.37 ± 0.02 |
| CLD | 99 ± 4 | 45 ± 2 | 0.65 ± 0.02 | 91 ± 3 | 0.32 ± 0.02 |
| ALLEGRO | 54 ± 2 | 31 ± 2 | 0.77 ± 0.01 | 86 ± 3 | 0.36 ± 0.02 |
| GRAiNITA | 43 ± 1 | 27 ± 1 | 0.81 ± 0.01 | 88 ± 5 | 0.34 ± 0.02 |
| crystal | 25 ± 1 | 22 ± 1 | 0.86 ± 0.01 | 87 ± 4 | 0.36 ± 0.02 |
| best | 17 ± 1 | 18 ± 1 | 0.89 ± 0.01 | 85 ± 5 | 0.36 ± 0.02 |

Widths are half of the central 68%. "Amplitude kept" is the mean of cos(Δm_s·δt); the error on S and C scales as its inverse.

## Why no flight cut

Efficiency for the reference against true decay time, in %, for a cut on the flight significance:

| Cut | 0–0.5 ps | 0.5–1 ps | 1–2 ps | 2–4 ps | All |
|---|---|---|---|---|---|
| none | 86 ± 2 | 84 ± 3 | 80 ± 3 | 84 ± 3 | 84 |
| above 1 | 70 ± 3 | 84 ± 3 | 80 ± 3 | 84 ± 3 | 79 |
| above 2 | 50 ± 3 | 82 ± 3 | 79 ± 3 | 84 ± 3 | 73 |
| above 3 | 38 ± 3 | 79 ± 3 | 78 ± 3 | 84 ± 3 | 69 |

Without a cut the efficiency shows no significant time dependence, which keeps the later fit simple. The flight significance is stored, so the choice stays open.

## Background before any BDT

Candidates in the B peak (±2.5 mass widths of each design), per 1,000 events:

| | Delphes | Reference, emulated | Crystal | CLD | Best |
|---|---|---|---|---|---|
| True signal | 806 | 816 | 806 | 784 | 820 |
| Wrong combinations in signal events | 69 | 79 | 29 | 89 | 17 |
| B0→K*0γ taken as φγ | 4 | 5 | 3 | 5 | 3 |
| Other candidates in K*γ events | 73 | 79 | 26 | 92 | 18 |
| Z→bb̄ | 16 | 18 | 2 | not run | not run |

- **B0→K*0γ:** the decay itself is 6.7 times more frequent than φγ (f_d/f_s = 4), so 4 per 1,000 means about 3% of the signal (± 2%).
  Tightening the φ window to ±10 MeV removes all of them here and keeps 90% of the signal. The perfect-PID scenario also removes all of them.
- **Z→bb̄ with perfect PID:** 2 of the 16 reference candidates remain. PID helps, but the sample is too small to say how much.

## Limits

- 1,000 events per sample: Z→bb̄ numbers are indications only, and nothing is known after a BDT.
- The reference tracker, vertex detector and field are used in every design. Two kaons 28 mrad apart still need a check in full simulation.
- The decay-time error uses one average photon resolution per design. It is right to about 20% (pulls 0.83–1.22).
- B0→φπ⁰, B0→φγ and Z→cc̄/ss̄ are not included. f_d/f_s is a repository convention, not re-checked.

## For the PI to decide

1. Accept this selection as the storage selection, with no flight cut?
2. Tighten the φ window to ±10 MeV offline? Proposal: yes, once a larger K*γ sample confirms it.
3. Next step. Proposal: the projection of S, C and A_ΔΓ per design with tagging power 23.6, 37.4 and 50%, first without background. Then a larger Z→bb̄ sample for a φγ BDT, which needs your approval.

## Reproduce

```bash
S=analysis/emulation/validation/run_chains.sh
V6=1 [CALO_DESIGN=cld] bash $S . DIR/cld phi_signal phi_kst phi_zbb       # DIR/delphes without CALO_DESIGN
myenv/bin/python studies/phigamma/chain_review.py DIR --out REVIEW.json
source external/FCCAnalyses/setup.sh; python3 studies/phigamma/cutflow.py --input SIGNAL_EDM4HEP --out CUTFLOW.json
```
Numbers: `docs/data/bs2phigamma_chain_20261223.json`. Outputs: EOS `calo_designs/studies/bs2phigamma_v6_chain_20261223/`.
Config: `config/bs2phigamma_reco_v6.json`. Inputs: pilot sample `bs2phigamma_v6_pilot`, `bkstgamma_v5_calo_100k` (first 1,000 events), central Z→bb̄ `events_000083138`.
