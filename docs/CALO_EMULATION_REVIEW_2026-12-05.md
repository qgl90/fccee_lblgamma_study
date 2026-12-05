# Calorimeter-design emulation for candidate neutrals: review note (2026-12-05)

Branch `rquaglia/calo-plugin-v5` (from `rquaglia/bs2mumugamma-v5`).

## Question

How do alternative FCC-ee ECAL designs change the Λb→Λγ, B(s)→μμγ and
B(s)→γγ analyses? The photon resolution enters, and so does whether the two
photons of a π⁰ (or η) are seen as one cluster (merged) or as two (resolved).
Merging matters in three places:
- Λπ⁰ and Λη feed-down under the Λb peak;
- merged-π⁰ fakes in Z→qq̄;
- B→π⁰π⁰ faking B→γγ.

## What was missing

`photon_smearing.h` (omp session, 2026-11-29) rebuilds a candidate photon from
its **unique** MC photon. A Delphes photon made of two MC photons has two MC
links, so it is not unique. Those candidates got mass −999 and were dropped
from every smeared design. Signal (direct photons) was unaffected; merged-π⁰
backgrounds were silently removed.

## Method (`analysis/studies/calo_emulation.h`, `calo_designs.py`)

1. **Rebuild from all links.** Each candidate neutral is rebuilt from all its
   MC links, plus the photon daughters of any π⁰/η parent.
2. **Merging rule per design.** The sibling photons merge with the seed if:
   - **tower:** they land in the same η–φ bin (Delphes IDEA: 0.02), or
   - **distance:** they are within `merge_size` mm on the ECAL front face
     (barrel r = 2250 mm, endcap |z| = 2500 mm).
3. **Smearing per cluster.**
   - Energy: σ(E)² = s²E + c²E² + n².
   - Direction: isotropic Gaussian noise, or, in tower mode, a uniform point
     inside the tower as the Delphes calorimeter does.
   - The 2 GeV threshold is applied.
4. **Veto mass.** The resolved sibling gives the mass a π⁰/η veto would see.
5. **Configuration.** Designs are listed in `config/calo_designs_v1.json` (Bs,
   B⁰, γγ configs point to it) and inline in
   `config/lb_reco_v5_calo_designs.json` (Λb).
   - Default: `calo_designs` is empty, so the nominal chain is unchanged.
   - `smearing_scenarios` (photon_smearing.h) is kept for comparability.

| Design | σ_E stochastic | angular | merge rule |
|---|---|---|---|
| idea_delphes | 3% | uniform in tower | tower 0.02 (closure reference) |
| idea_crystal | 3% | 7.5 mrad | 10 mm |
| cld | 17% | 2 mrad | 5 mm |
| allegro | 10% | 2 mrad | 5 mm |
| grainita | 11% | 3 mrad | 10 mm |
| best | 1.5% | 2 mrad | 5 mm |
| scan_d2 … scan_d45 | 3% | 7.5 mrad | 2, 5, 10, 20, 30, 45 mm |

The resolution terms are the omp session's indicative concept values. The
cell sizes are indicative and are scanned. The constant term (0.5%) and the
noise term (2 MeV) are the same for all designs.

## Validation (1,000 events per sample, chunk 0 of the forced v5 samples)

**Tower rule against Delphes, truth level.** On Λb→Λπ⁰ (8,470 π⁰→γγ), the
same-0.02-tower rule agrees with Delphes's own merging (both π⁰ photons linked
to one reco photon) for 99.7% of π⁰ with both photons linked.

Delphes IDEA merged fraction against π⁰ energy:

| π⁰ energy (GeV) | merged | median opening (mrad) |
|---|---|---|
| 0–15 | 0% | — |
| 15–20 | 8% | 18 |
| 20–30 | 17% | 13 |
| 30–50 | 31% | 9 |

**idea_delphes closure against nominal Delphes** (Stage 1 v5):

| Sample | candidates | nominal median / width (MeV) | idea_delphes median / width (MeV) |
|---|---|---|---|
| signal (truth-matched) | 520 | 5619 / 84 | 5618 / 81 |
| Λπ⁰ (all) | 479 | 5285 / 381 | 5252 / 387 |
| Λη (all) | 419 | 5192 / 325 | 5210 / 342 |

Width means IQR/1.35. A Gaussian 7.5 mrad direction gave 103 MeV and a
tower-centre snap gave 69 MeV; uniform-in-tower (0.02/√6 = 8.2 mrad, matching
the 8.1 mrad the omp session measured from the calorimeter-hit positions)
closes.

## First physics observations (1k, indicative only)

- **Merging moves Λπ⁰.**
  - 5–10 mm cells: no π⁰ merges and Λπ⁰ moves down (median about 5160 MeV;
    76% stays in 4.7–6.5 GeV, against 85% nominal).
  - 45 mm (tower-like): 42% merge and Λπ⁰ moves up to 5507 MeV, under the
    signal.
- **The π⁰/η veto is set by the angular resolution, not the energy
  resolution** (m² ∝ E₁E₂θ²).
  - Own-sibling π⁰ veto efficiency on Λπ⁰: 12–16% at IDEA angles, 38–41% at
    2 mrad (CLD, ALLEGRO, best), even with 17% stochastic resolution for CLD.
  - η veto on Λη: 26% against 46–53%.
- **Signal mass width:**

| | IDEA (Delphes) | crystal 7.5 mrad | CLD | ALLEGRO | GRAiNITA | best |
|---|---|---|---|---|---|---|
| width (MeV) | 81 | 95 | 118 | 71 | 83 | 34 |

## Limitations

- **Truth-level emulation of the candidate's own π⁰/η photons only.**
  - Overlaps with unrelated photons (jet activity) are not modelled.
  - It is not a regenerated Delphes sample.
  - Granularity effects on other objects (track–cluster matching, isolation)
    are not modelled.
- **BDT inputs stay nominal.** Stage 2 uses the nominal BDT score and
  selection; each design changes only the candidate neutral. Design-dependent
  BDT inputs such as E_γ and isolation are not re-evaluated.
- **Z→qq̄ backgrounds need a Stage 1 rerun.** Their merged-π⁰ content per
  design needs a Stage 1 rerun on the central samples (not yet done). A first
  σ(α_γ) per design keeps the nominal combinatorial.
- **Indicative cell sizes and resolutions.** The cell-size scan covers the
  range.

## Next steps

1. 100k per Λb sample: signal, PHSP, Λπ⁰, Λη (running). Then per-design fit
   inputs and α_γ toys.
2. γγ pilot: Bs/B⁰→γγ, B⁰/Bs→π⁰π⁰, π⁰η, ηη, 1k each (running). Then 100k,
   and the Bs/B⁰ separation with the merged-π⁰π⁰ contamination per design.
3. Bs/B⁰→μμγ per design with the Zbb campaign, then limit-setting reach for
   μμγ and γγ against inclusive Zbb, Zcc, Zss and Zqq with flavour tagging.
4. Add Bs→K*⁰γ against B⁰→K*⁰γ: a new K⁺π⁻γ builder; mass separation per
   design; Bs→φγ misidentification; K*π⁰ / K*η merged backgrounds; ratio,
   A_CP and polarisation observables.

**PI decisions pending:** which designs and cell sizes are the reference set;
whether the Z→qq̄ per-design Stage 1 rerun is worth the Condor time.
