# Calorimeter study: status review (2026-12-06)

The PI asked for a review of the whole calorimeter study before any larger run of the γγ cluster
prototype. This note lists what exists, what is valid, what is superseded or exploratory, the
inconsistencies found, and a proposed order of work. Nothing was changed or rerun for this review.

Sources:
- review notes `docs/CALO_EMULATION_REVIEW_2026-12-05.md`, `docs/DELPHES_SETUPS_REVIEW_2026-12-05.md`,
  `docs/ALFA_CARD_ASSESSMENT_2026-12-05.md`, `docs/EVENT_ENTRY_MT_REVIEW_2026-12-06.md` and
  `docs/GG_PI0_VETO_COST_REVIEW_2026-12-06.md`;
- `docs/summary/summary.json`;
- the site generator `tools/radiative_site/`;
- the Condor status files in `work/condor_tasks/`.

## 1. What the study is

The question is how alternative FCC-ee ECAL designs change the radiative-b programme:
- the photon energy and angle resolution, which set the B mass width and the Bs/B0 separation;
- the π0/η merging, which decides merged against resolved;
- the photon threshold;
- the π0/η vetoes.

The modes are Λb→Λγ, Bs/B0→μμγ, Bs/B0→γγ and B0/Bs→K*0γ. Every design result so far is a
**truth-level emulation** on Delphes IDEA samples, not a regenerated detector sample. Full simulation
may be needed to settle the ECAL models (PI, 2026-12-06).

## 2. Two emulation models now coexist

| | Stage 1 `calo_emulation.h` (v1/v2 design tables) | offline `gg_pi0_veto_designs.py` / `gg_cluster_builder.py` |
|---|---|---|
| scope | the candidate neutral plus its own π0/η siblings | every final-state MC photon in the event (and K0L at 30% in the prototype) |
| used for | all published per-design results (widths, separation, vetoes on Λb feed-down, limit reach, Zbb campaign `*_calo_*` columns) | γγ π0/η veto cost and the cluster-builder prototype (exploratory) |
| angular term | constant per design (v1); v2 adds the energy-dependent form, used by the ALFA row only | the v1 constants (noise scan), or the energy-dependent form (`--scan angular`) |
| thresholds | 2 GeV for every design | 2 GeV for candidates; scanned soft cutoff for partners |
| closure | idea_delphes closes on Delphes IDEA (Λb width 81 against 84 MeV) | idea_delphes partners reproduce the Delphes-partner veto cost (13.8 / 8.9 / 2.6% against 13.2 / 9.2 / 3.2%) |

They share the design table and the merge and smearing rules. They are not yet one code path. A
Stage 1 port of the cluster builder must replace both with a single definition.

## 3. Status per result

**Valid and frozen** (still the reference as published):
- the emulation method and the closure on Delphes IDEA (`CALO_EMULATION_REVIEW`);
- the Delphes setups comparison at 1k: original, new Delphes, 3 T, upstream IDEA, ALFA (`DELPHES_SETUPS_REVIEW`);
- per-mode BDTs and the Z→bb, Z→cc/ss/ud campaigns (all modes), which include the per-design candidate columns;
- the γγ Z→bb fake topology, the threshold scans and the Delphes and per-design (v1) veto costs.

**Superseded** (kept for the record):
- the 2026-11-29 truth-rebuild smearing (drops merged π0);
- the 2026-11-30 design matrix (IDEA at 7.5 mrad Gaussian);
- `gg_design_breakdown_cut0p4_20261206.json` (event_entry bug).

**Exploratory** (2026-12-06):
- the energy-dependent angular scan;
- the cluster-based γγ builder prototype (1k events per sample).

## 4. Inconsistencies and gaps found

1. **The reference card is not decided, and every "IDEA" row describes our old card.**
   - Our card places the photon uniformly inside a 0.02 tower: photon δη = 8.5 mrad.
   - The upstream IDEA card gives 0.39–0.47 mrad, and B peaks ~3× narrower (Λb 89 → 28 MeV, γγ 127 → 43 MeV).
   - The idea_delphes design row is therefore the pessimistic old card, not the IDEA detector concept.
   - PI decision pending since 2026-12-05.
2. **The design table angular terms are not consistent with their own notes.**
   - idea_crystal uses a constant 7.5 mrad, which is the old IDEA-tower value. The site itself calls the
     2026-11-30 matrix built on it superseded (`build_site.py` status page).
   - A 1×1 cm² crystal at 2.25 m has a 4.4 mrad pitch (1.3 mrad pitch/√12) before shower centroiding.
   - With the upstream IDEA card term, the crystal γγ veto cost drops from 10.6% to 1.5% at 0.2 GeV.
     Every published per-design result for idea_crystal (widths, separation, vetoes, limit reach) uses 7.5 mrad.
   - The GRAiNITA row (11%/√E, 3 mrad constant) differs from the ALFA card (GRAiNITA ECAL:
     1.7%/√E + 1.5%, √(0.80²/E + …) mrad). This is already listed as "inputs to verify" (v2 has an ALFA row).
   - The CLD, ALLEGRO and best rows are "indicative" (omp session values, no source); their angular terms are 2 mrad constants.
3. **The published per-design signal results use incomplete or pilot samples**
   (`presentations/calo_designs_20261205/signal_designs_summary.json`, `limit_reach_summary.json`):
   - γγ: 1k pilot for both signals, B0→π0π0 and the limit reach (839 / 853 truth-matched candidates);
   - μμγ: older `bmumugamma_v5_calo_100k` Stage 1, incomplete for B0 (5,327 against 59,284 for Bs);
   - K*γ: `bkstgamma_v5_calo_100k`, Bs incomplete (1,897 against 95,465 for B0); limit reach with "3,000 generated" for the rare mode;
   - Λb, Λπ0 and Λη: 100k.
   The complete superset Stage 1 with all designs now exists: `sig_v5_mva_*` γγ 300/300 jobs
   (incl. B0→π0π0), μμγ 200/200, K*γ 184/200 (16 Bs→K*γ Stage 0 chunks still lost). The pages and the
   2026-12-05 deck have not been refreshed with them. The γγ and twin-mode limit reach is the most
   affected (tails of DSCB fits on 10³ events).

4. **The threshold axis is missing.**
   - All designs keep the 2 GeV candidate threshold, because the Delphes Photon collection stops there.
   - ALFA's 0.2 GeV threshold raises the γγ efficiency 0.86 → 0.95 (setups note).
   - The whole-event emulation can now apply a candidate threshold below 2 GeV from MC photons (new
     capability). It is not used yet, and the photon-threshold axis has been on the pending list since 2026-12-05.
5. **The backgrounds per design are only partly per design.**
   - The Z→bb/cc/ss/ud campaigns emulate only the candidate neutral (own siblings).
   - The BDT score, photon isolation and other inputs stay Delphes IDEA for every design.
   - Whole-event emulation exists only offline, for the γγ veto.
   - The Λb per-design combinatorial, K*γ and μμγ per-design Z→bb are not done (Λb Stage 2 on the v5 campaign: todo).
6. **The γγ veto chain rests on Delphes inputs.**
   - The selection BDT is trained on Delphes photons.
   - The veto results are therefore "veto after a Delphes BDT"; the BDT is not re-optimised with the veto or per design.
7. **The event_entry readback bug is fixed.**
   - In-job per-design results are not affected.
   - Every new production should set `stage1.input_entry: true`.
8. **Statistics.**
   - The γγ cluster prototype has 11 Z→bb candidates per 1k events.
   - The γγ survivors at BDT > 0.9 are 38 candidates.
   - Λb, γγ and K*γ peaking-background shapes are from 1k pilots (100k per design: todo).

## 5. Per-mode summary

| mode | signal per design | peaking / feed-down | Z→qq̄ per design | veto / merging | sensitivity per design |
|---|---|---|---|---|---|
| Λb→Λγ | 100k (published) | Λπ0, Λη 100k done | candidate-level columns in the campaign; Stage 2: todo | own-sibling π0/η veto (v1 angular) | σ(α_γ) per design with the nominal combinatorial |
| Bs/B0→μμγ | published: Bs 100k, B0 incomplete (5k); complete in `sig_v5_mva_mumu` | none (B→πππ0 via π→μ misID: proposed) | BDT survivors 0 after the m(μμ) vetoes (Delphes) | — | no per-design limit reach in `limit_reach_summary.json` (γγ and K*γ only) |
| Bs/B0→γγ | published from the 1k pilot; 100k in `sig_v5_mva_gg` | B0→π0π0 100k done; π0η, ηη 1k | candidate-level columns; π0 topology and the veto offline | veto cost per design (v1 and angular), cluster prototype | limit reach (1k shapes) |
| B0/Bs→K*0γ | published: B0 100k, Bs incomplete (1.9k); `sig_v5_mva_kst` Bs 84/100 | K*π0, K*η, φγ, ρ0γ 1k pilots | candidate-level columns; survivors with the final BDT | — | limit reach (Bs shape from 1.9k) |

## 6. Proposed order of work (PI decisions)

1. **D1: the reference card.** Adopt upstream IDEA (new Delphes) as the reference, or keep the old card
   as the reference with a re-based design table. This sets what the "IDEA" row means.
2. **D2: a design table v3** (new file, v1 and v2 kept):
   - energy-dependent angular terms for every design, with sources: upstream IDEA card for the crystal,
     ALFA card for GRAiNITA, and literature or the design groups for CLD and ALLEGRO, or keep them as an explicit scan;
   - GRAiNITA re-based on the ALFA card values;
   - a per-design candidate photon threshold as an axis.
3. **Re-derive the per-design signal results with the 100k samples and the v3 table** as new named
   outputs (the 1k pilot results stay): widths, Bs/B0 separation, Λb feed-down vetoes, limit reach, deck refresh.
   - This is offline on the existing Stage 1 for the v1 table.
   - A v3 table with new angular terms needs a Stage 1 rerun of the signal (Condor, ~1 h), or the
     offline whole-event emulation from the EDM4hep.
4. **Unify the emulation:** one definition for the candidate and for the whole event (clusters, mask,
   thresholds). The cluster-builder Stage 1 port then follows the prototype rules agreed on 2026-12-06.
5. **Then the γγ cluster prototype on more Z→bb** (20k–100k events, offline), with the v3 table. After
   that, the Stage 1 named builder with isolation on clusters and the BDT retrained per design.
6. **Backgrounds per design for the other modes:** Λb Stage 2 on the campaign, and K*γ and μμγ
   per-design Z→bb with the v3 table.

The full-simulation caveat applies to every step: these are truth-level ECAL models.

## Decision D1 (PI, 2026-12-06): reference card

**The reference is our IDEA card** (`cards/card_IDEA.tcl`), the card of the central winter2023
Z→qq̄, bb̄, cc̄, ss̄ samples. Every other calorimeter option is a variant, evaluated in one of two ways:
- **emulation** on the pre-produced samples (the design tables, `calo_emulation.h`, the offline whole-event emulation);
- **a Delphes rerun by us** with updated cards (upstream IDEA, ALFA, the scenario cards in `config/delphes/`).

Consequences for this review:
- The idea_delphes row is the reference, not a "pessimistic old card". Item 4.1 is resolved: its
  0.02-tower photon direction (8.5 mrad) is the reference behaviour, and the design emulation closes on it.
- Upstream IDEA (0.4 mrad photon direction) and ALFA are rerun-Delphes variants, compared with the
  reference on the same generator events (`DELPHES_SETUPS_REVIEW`).
- Item 4.2 stands: the variant rows (crystal, CLD, ALLEGRO, GRAiNITA, best) need sourced,
  energy-dependent angular terms (D2). The upstream IDEA card is one source for the crystal row.
- Background samples stay the central reference production. Variants change them only through
  emulation, or through private Delphes reruns.

## Decision D2 (PI, 2026-12-06): design table v3

**Table.** `config/calo_designs_v3.json` is a new file; v1 and v2 are unchanged.
- **Reference** idea_delphes: unchanged.
- **idea_crystal:** IDEA card energy terms (3%/√E + 0.5% + 2 MeV) and the upstream IDEA card photon
  θ resolution √(0.78²/E + 0.68²/E² + 0.07²) mrad.
- **cld:** 15%/√E (CLD note, arXiv:1911.12230).
- **allegro:** 7.5%/√E LAr (FCC FSR Vol. 1, arXiv:2505.00272).
- **CLD and ALLEGRO angular terms:** no published photon angular resolution was found. a = 2 mrad/√E is
  an **assumption**, with a band in the extra rows `*_ang0p8` and `*_ang4`.
- **grainita:** ALFA card (1.7%/√E + 1.5%, 0.01 towers, √(0.80²/E + 0.52²/E² + 0.15²) mrad).
- **best:** 1.5%/√E with 0.8 mrad/√E.
- **Threshold axis:** 0.2 / 0.5 / 1 / 2 GeV. Stage 1 can only emulate thresholds of 2 GeV and above
  (candidates come from the Delphes Photon collection); lower thresholds go through the offline
  whole-event emulation.
- The merge-distance scan rows (scan_d*) stay v1 results.

**Configs.**
- Reco configs `config/*_reco_v5_mva_calo_v3.json` and `config/lb_reco_v5_calo_designs_v3.json`:
  copies with only the design table changed. The Λb chain reads an inline list, so no shared code changed.
- Studies `config/studies/sig_v5_calo_v3_{gg,kst,mumu}.yaml` and `lbgamma_v5_calo_v3_100k.yaml`,
  with `input_entry: true` and outputs on EOS lbdt3 under the new names.

**Validation** (1k events per sample, local `*_smoke` studies, `studies/calo_designs/compare_design_tables.py`,
frozen in `docs/data/calo_designs_v3_validation_20261206.json`; widths v1 → v3 in MeV, truth-matched signal):

| mode | nominal | idea_delphes | idea_crystal | cld | allegro | grainita | best |
|---|---|---|---|---|---|---|---|
| B0->gamma gamma | 132 → 132 | 126 → 126 | 158 → 38 | 183 → 157 | 115 → 82 | 139 → 58 | 46 → 25 |
| B0->K*0 gamma | 92 → 92 | 82 → 82 | 102 → 27 | 124 → 105 | 76 → 54 | 92 → 44 | 35 → 21 |
| Bs->mu mu gamma | 57 → 57 | 59 → 59 | 65 → 23 | 98 → 85 | 62 → 46 | 78 → 30 | 25 → 15 |
| Lb->Lambda gamma (signal_physics) | 82 → 84 | 80 → 81 | 97 → 29 | 118 → 101 | 74 → 54 | 89 → 45 | 32 → 20 |

- **Unchanged rows.** The nominal Delphes mass and the idea_delphes row are unchanged (identical on the
  same events; Λb compared on different event sets).
- **Cross-check.** The emulated crystal row reproduces the real upstream IDEA Delphes rerun: Λb 29 / 28,
  μμγ 23 / 23, K*γ 27 / 32, γγ 38 / 43 MeV.
- **Production.** The 100k v3 Stage 1 was submitted 2026-12-06: Condor clusters 13815229–13815232,
  724 jobs (γγ 300, K*γ 184, μμγ 200, Λb 40).
- **Next.** Refresh the per-design results from these outputs as new files (`*_v3`); the
  2026-12-05 results stay.
