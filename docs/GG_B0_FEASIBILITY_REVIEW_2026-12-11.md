# Review note: B⁰/B_s → γγ feasibility presentation and full-background answer (2026-12-11)

## Question

Which calorimeter designs make the Standard Model B⁰ → γγ yield experimentally
reachable at Tera-Z, once the measured Z → bb, Z → cc, Z → ss and Z → ud
backgrounds and the B⁰ → π⁰π⁰ feed-down are included, and what would the PI need
to endorse before quoting a 5σ design?

This note accompanies the self-contained presentation
`presentations/b0_gammagamma_feasibility_20261211/` and the
`bgammagamma.html#feasibility` website section. It is a presentation review of
the frozen 2026-12-10 reach, not a new fit.

## Assumptions and method

- Reference detector: `cards/card_IDEA.tcl`; nominal, IDEA towers, IDEA crystal,
  CLD, ALLEGRO, GRAiNITA and the idealised `best` are design scenarios.
- Nominal chain: `docs/agents/V5_NOMINAL_CHAIN.md`, with 100k v3 signal and
  B⁰ → π⁰π⁰ production. Candidate construction precedes truth labelling. The
  observable selection uses Delphes photons, the original-thrust hemisphere and
  a sign-invariant pair rule; no truth, π⁰/η mass, opening angle, merged-cluster
- Frozen fit: `studies/calo_designs/gg_sm_reach.py`,
  `docs/data/gg_sm_reach_20261210.json`. **70 outer Poisson bins of 20 MeV over
  4.6–6.0 GeV**. Per-design B⁰/B_s DSCB shapes use **internal 5 MeV fit bins and
  a 1 MeV integration grid**. The B⁰, B_s and total Z normalisations float;
  B⁰ → π⁰π⁰ is fixed. One weighted exponential per measured Z flavour uses the
  actual-cut slope and physical weight.
- The γγ BDT has **25 inputs**, including ten associated/other-jet Weaver scores.
  There is **no explicit b-jet requirement or rectangular b-tag veto**; the
  classifier was trained against Z → bb candidates only. Z → cc/ss/ud therefore
  remain in the measured background and are not removed by a b-tag efficiency.
- BDT cut is selected per design on Z(B⁰) **with** the veto scenario. Expected
  Z = sqrt(2ΔNLL) from the profile likelihood; the Fisher matrix gives yield
  precision. The B⁰ limit is the expected 95% CL bound with its yield set to zero.
- Physical normalisation: N_Z = 6×10¹²; B(Z → bb/cc/ss/ud) =
  0.15/0.1203/0.156/0.272; f_d = 0.4 and f_s = 0.1 are repository conventions;
  N(B⁰) = 7.2×10¹¹ and N(B_s) = 1.8×10¹¹. B(B⁰ → γγ) = 1.352×10⁻⁸,
  B(B_s → γγ) = 2.964×10⁻⁷, B(B⁰ → π⁰π⁰) = 1.46×10⁻⁶, B(π⁰ → γγ) = 0.98823;
  effective π⁰π⁰ product = 1.425833858034×10⁻⁶.
- `pi0_0p2_eta_1p0`: signal and Zbb scale factors measured; Zcc/Zss/Zud assumed
  equal to Zbb; factors measured at BDT > 0.4 and factorised to the tighter
  selected cuts. **PI endorsement is pending.** The fixed π⁰π⁰ yield is not
  scaled by the veto.

The presentation renderer `studies/calo_designs/gg_b0_feasibility.py` only reads
the frozen JSON and makes figures/tables. It does not rerun generation,
reconstruction, BDT training, veto measurement, the reach fit, or the v5 yields.

## Exact comparison

All designs use the same frozen candidate collection, background model and BDT
scan. Only the per-design signal/π⁰π⁰ shapes and measured signal/Zbb veto
factors change. BDT scan: 0.4, 0.7, 0.9, 0.95, 0.98, 0.99, 0.995, 0.998, 0.999,
0.9995, 0.9998, 0.9999, 0.99995, 0.99998. Selected points are 0.9999 for
nominal/IDEA towers/GRAiNITA/`best`, and 0.99995 for crystal/CLD/ALLEGRO. All
selected profile fits converged.

| design | BDT | DSCB σ [MeV] | Z(B⁰), no veto | Z(B⁰), veto |
|---|---:|---:|---:|---:|
| nominal IDEA | 0.9999 | 139.11 | 0.553 | 0.983 |
| IDEA towers | 0.9999 | 139.11 | 0.556 | 0.989 |
| IDEA crystal | 0.99995 | 36.05 | 2.527 | 4.733 |
| CLD | 0.99995 | 149.37 | 0.518 | 1.009 |
| ALLEGRO | 0.99995 | 77.35 | 1.233 | 2.347 |
| GRAiNITA | 0.9999 | 59.03 | 1.687 | 3.228 |
| best | 0.9999 | 25.02 | 3.135 | 5.892 |

The `best` B⁰ upper limit improves from 8.45×10⁻⁹ without veto to
4.4892630065×10⁻⁹ with veto. B_s significance is 16.823 → 31.600.

Expected yields before → after veto:

| design | B⁰ | B_s | total Z | π⁰π⁰ |
|---|---:|---:|---:|---:|
| nominal | 4,410.95 → 3,885.97 | 23,991.86 → 21,691.68 | 28.604M → 6.974M | 21,702.33 unchanged |
| best | 4,410.75 → 4,327.29 | 23,994.53 → 23,640.69 | 28.604M → 7.763M | 8,705.57 unchanged |

For `best`, the measured scale factors are B⁰ 0.9811, B_s 0.9853 and Zbb
0.2714. Fake rejection outweighs signal loss. Crystal keeps 0.9713/0.9783 of
B⁰/B_s and 0.2665 of Zbb.

## Event counts and denominators

- Frozen candidate collection: 1,330,816 rows = 90,849 B⁰ → γγ, 90,276 B_s → γγ,
  33,476 π⁰π⁰, 211,231 Zbb, 226,349 Zcc, 303,342 Zss and 508,221 Zud.
  These are candidate rows, not generated decays or expected physical yields.
- Signal efficiency denominator: 100,000 generated decays per mode. Numerator:
  distinct `(file, event_entry)` pairs after the BDT cut and fit-range
  requirement. Both self-conjugate final states are included.
- Zbb: 438,738,637 raw input events = 43,959,184 slice + 394,779,453 soft.
  Effective events = 394,779,453 + 0.25 × 43,959,184 = 405,769,249; the slice is
  the 25% test split and gets 4× the soft weight. Weight = 2,218.009379/candidate.
- Zcc/Zss/Zud: 49,963,005 / 49,863,503 / 49,824,226 processed events;
  weights = 14,446.689 / 18,771.244 / 32,755.150 per candidate.
- At BDT > 0.9999: raw Zbb/Zcc/Zss/Zud = 199/86/87/771; expected = 0.475/1.242/
  1.633/25.254 million. At BDT > 0.99995: raw = 104/33/39/351; expected =
  0.237/0.477/0.732/11.497 million. Z → ud dominates.
- π⁰π⁰ fake diagnostic: fraction of 100,000 generated forced decays with at
  least one candidate in the stated ±100 MeV window before BDT. It is not the
  fit-yield denominator and not an inclusive Z → bb yield.

## Observed effect

- **Only the idealised `best` design crosses the 5σ benchmark: 5.892 with the
  named veto.** IDEA crystal is nearest at 4.733. Without the veto no design
  reaches 5σ (`best`: 3.135).
- Fine energy and angular resolution separates the twin peaks and reduces the
  high-mass tail under B⁰. Crystal/best resolve more π⁰ → γγ fake partners,
  allowing the veto to remove fakes while retaining prompt signal.
- CLD remains near 1σ because its stochastic term and broad response overwhelm
  its fine pixels: granularity alone is not sufficient.
- The older Zbb-only result is not the current answer: light flavours are the
  dominant background, not a correction.

## Limitations

- Tight-cut MC statistics are small: 86 Zcc and 87 Zss at 0.9999; 33 Zcc and
  39 Zss at 0.99995. Per-flavour slopes and reach carry unquantified MC-shape
  uncertainty. The 0.99998 tail is MC-limited and not a working point.
- Zcc/Zss/Zud veto efficiencies are not measured; factorisation is assumed.
  The veto factors themselves are measured at BDT > 0.4, not at the selected
  tight cuts.
- Fake-Z mass shapes and BDT inputs are nominal Delphes for every design.
  Signal efficiency uses the same production as BDT training, so it is not an
  independent signal test.
- The BDT is not an explicit b-jet tag: ten Weaver scores are inputs, but there
  is no rectangular tag requirement and the training background is Z → bb only.
  A new opposite-hemisphere b-tag scenario would need signal efficiency and
  mistag rates measured separately on all four Z flavours.
- No systematics, fit-model uncertainty, data-driven background normalisation,
  photon-misID, non-Z background set, or exhaustive radiative-B cocktail
  decomposition.
- **The 5σ Asimov line alone does not establish experimental feasibility.**
  These limitations must travel with every quoted number.

## PI decision and next step

1. Endorse `pi0_0p2_eta_1p0`, including Zcc/Zss/Zud = Zbb factorisation, or
   require direct light-flavour veto measurement first.
2. Accept the 0.9999/0.99995 working-point family with the MC-statistics
   caveat, or require larger tight-cut background production.
3. Require a defined cluster builder, resource estimate and acceptance criteria
   before any larger Zbb cluster-prototype campaign; none is proposed here.
4. Before a measurement proposal: independent signal production, shape and
   systematics treatment, per-design fake-shape strategy, photon-misID and
   non-Z background studies.

Deck, figures, source hashes and exact reproduction commands are in the
presentation README. The website presents the same frozen snapshot; the
v1/v2/v3 historical sections remain labelled and unchanged.
