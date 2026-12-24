# Review note: B → γγ SM reach with measured Z → bb and Z → cc/ss/ud backgrounds (2026-12-10)

## Question

How far can the FCC-ee radiative-B programme reach in B⁰ → γγ and B_s → γγ when the inclusive
Z → qq̄ background is measured rather than represented by a flat combinatorial, and how does the
answer change with the calorimeter design and a π⁰/η veto?

The previous limit-reach scans (v1 and v3 100k) remain frozen: they use a flat combinatorial and no
BDT. The earlier measured-background collection contained only Z → bb. This note is the separate
SM-reach estimate with measured Z → bb, Z → cc, Z → ss and Z → ud.

## Method and assumptions

- `studies/calo_designs/gg_sm_reach.py`, input `/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet`
  (1,330,816 candidate rows), output `docs/data/gg_sm_reach_20261210.json`, figure
  `studies/calo_designs/figures/gg_sm_reach.png`. Exact reproduction commands are on the
  [γγ page](https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/bgammagamma.html) source block and in `tools/radiative_site/build_site.py`.
- Binned Poisson model in m(γγ) = 4.6–6.0 GeV, 20 MeV bins. Components: B⁰ → γγ (SM
  1.352×10⁻⁸), B_s → γγ (SM 2.964×10⁻⁷), fixed B⁰ → π⁰π⁰ fakes (PDG rate × B(π⁰ → γγ)²),
  and Z → qq̄ with one weighted exponential per flavour, each normalised before the Asimov fit and
  the total Z → qq̄ normalisation left free. Shape and flavour composition are evaluated at the
  actual BDT cut.
- Signal shape and efficiency: truth-matched v3 100k, binned DSCB (5 MeV fit bins, 1 MeV
  integration grid). Efficiency denominator is 100,000 generated decays per signal mode; the
  numerator is the number of distinct `(file, event_entry)` pairs after the BDT cut and mass-range
  requirement. Candidate building precedes truth labelling; truth is not an input selection.
  B⁰ and B_s are self-conjugate final states.
- Background weights: N_Z = 6×10¹², B(Z → bb) = 0.15, B(Z → cc) = 0.1203,
  B(Z → ss) = 0.156, B(Z → ud) = 0.272 (uubar + ddbar, equal-down-type assumption; see
  `config/radiative_bf_reference.json`). Z → ss is not a direct strange-only measurement.
- Z → bb collection: 4,698 files; 43,959,184 slice events (test split, weight ×4) and
  394,779,453 soft-cut events (weight ×1), giving 405,769,249 effective events and weight
  2,218.009 per candidate. Z → cc/ss/ud: 500 central files per flavour, 49,963,005 /
  49,863,503 / 49,824,226 input events; weights 14,446.689 / 18,771.244 / 32,755.150 per
  candidate. The γγ collection contains 211,231 Zbb rows, 226,349 Zcc, 303,342 Zss and 508,221
  Zud rows before the analysis mass/BDT requirements, plus 90,849 B⁰ → γγ, 90,276 B_s → γγ and
  33,476 B⁰ → π⁰π⁰ signal-production rows.
- BDT inputs are nominal Delphes IDEA for every design; the fake mass shape is the nominal
  Delphes m(γγ) for every design. The design dependence enters the signal/π⁰π⁰ shapes and the
  measured signal/Zbb veto factors. No systematics and no background-shape uncertainty are included.
- Veto scenario `pi0_0p2_eta_1p0`: signal and Z → bb efficiencies measured in
  `docs/data/gg_pi0_veto_designs_angular_20261206.json`; Z → cc/ss/ud efficiency is **assumed**
  equal to Z → bb by factorisation, not measured. Veto factors are measured at BDT > 0.4;
  factorisation with the tighter cut is assumed. The BDT cut is selected per design on the B⁰
  significance **with** this veto scenario. PI endorsement of the scenario is pending.
- The signal sample is the same production used for BDT training; it is not an independent signal
  sample. This is an expected Asimov-reach estimate, not an observation claim.

## Exact comparison and event counts

Same candidate collection, background model and scan for every design; only the design shapes and
veto factors change. The scan is BDT > 0.4, 0.7, 0.9, 0.95, 0.98, 0.99, 0.995, 0.998, 0.999,
0.9995, 0.9998, 0.9999, 0.99995, 0.99998. Best cuts: nominal/IDEA towers/GRAiNITA/best
0.9999; crystal/CLD/ALLEGRO 0.99995. Every recorded profile fit converged.

At BDT > 0.9999, 199 Zbb, 86 Zcc, 87 Zss and 771 Zud candidates remain in the fit range,
corresponding to 0.475, 1.242, 1.633 and 25.254 million expected background events. At 0.99995
the counts are 104/33/39/351 and 0.237/0.477/0.732/11.497 million. Z → ud therefore dominates
the expected background. Slopes at 0.9999 are 1.32 (Zbb), −0.54 (Zcc), −0.45 (Zss), −0.07
(Zud), in the convention exp(−k m).

| design | best BDT | Z(B⁰), no veto | Z(B⁰), veto | Z(B_s), no veto | Z(B_s), veto | σ(B_s)/B_s, no veto | σ(B_s)/B_s, veto | 95% CL UL B(B⁰), veto |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| nominal IDEA | 0.9999 | 0.55 | 0.98 | 3.0 | 5.4 | 33.7% | 18.5% | 2.69×10⁻⁸ |
| IDEA towers | 0.9999 | 0.56 | 0.99 | 3.0 | 5.4 | 33.5% | 18.4% | 2.68×10⁻⁸ |
| crystal | 0.99995 | 2.53 | 4.73 | 13.5 | 25.5 | 7.4% | 4.0% | 5.59×10⁻⁹ |
| CLD | 0.99995 | 0.52 | 1.01 | 2.8 | 5.6 | 36.3% | 17.9% | 2.62×10⁻⁸ |
| ALLEGRO | 0.99995 | 1.23 | 2.35 | 6.6 | 12.8 | 15.2% | 7.8% | 1.13×10⁻⁸ |
| GRAiNITA | 0.9999 | 1.69 | 3.23 | 9.1 | 17.9 | 11.0% | 5.6% | 8.20×10⁻⁹ |
| best | 0.9999 | 3.14 | 5.89 | 16.8 | 31.6 | 6.0% | 3.2% | 4.49×10⁻⁹ |

The veto improves every quoted figure of merit at its selected working point. For the best design,
B⁰ significance rises 3.14 → 5.89 and the B⁰ upper limit improves 8.45×10⁻⁹ → 4.49×10⁻⁹. The
gain is larger than a simple signal-efficiency argument because the veto also removes the dominant
fake background. The ranking follows the mass resolution and the merged/resolved π⁰ response:
best/crystal separate the B peaks and reject the fake topology; CLD's broad B⁰ peak and large-angle
response leave it below nominal despite its different stochastic term.

For the best design the B⁰ significance rises monotonically to 0.9999 (1.90 at 0.999 without veto,
3.14 at 0.9999), is flat at 0.99995 (3.13) and falls at 0.99998 (2.37). The selected point is a
real optimum of this scan, not the previous cut boundary. At 0.99998 only 24/10/9/91 Zbb/Zcc/Zss/
Zud candidates remain; the tighter tail is not a credible publication working point.

## Limitations

- Tight-cut MC statistics: at the selected 0.9999 point the smallest flavour samples are 86 Zcc
  and 87 Zss; at 0.99995 they are 33 Zss and 39 Zud. The per-flavour exponential slopes and the
  expected reach therefore carry unquantified MC-shape uncertainty, even though all Asimov profile
  fits converged and the total-raw-count flag is false. The 0.99998 tail is explicitly MC-limited.
- Z → ud dominates the expected background; its 0.272 branching fraction combines uubar and ddbar
  with the equal-down-type assumption. A strange-only Z → ss measurement is not used.
- The Z → cc/ss/ud veto efficiency is assumed from Z → bb, not measured. The fake mass shape is
  nominal Delphes for every design. BDT inputs are nominal for every design.
- Signal efficiency uses the BDT-training production. No independent signal sample, no data-driven
  background normalisation, no systematics, no fit-model uncertainty.
- Runtime warnings occur in DSCB tail evaluation at the tightest cuts. The quoted fits converged;
  the warnings are another reason not to use 0.99998.

## PI decision points

1. Endorse `pi0_0p2_eta_1p0` as a named scenario, including the Z → cc/ss/ud = Z → bb
   factorisation, or request a direct light-flavour veto measurement first.
2. Accept 0.9999/0.99995 as the working-point family, with the MC-statistics caveat, or require
   a larger tight-cut background production before quoting numbers.
3. Approve a defined cluster-builder prototype and resource envelope (20k–100k Z → bb events,
   offline), with acceptance criteria, before a larger background run.
4. Separate open items remain: π → μ misidentification for μμγ, permanent EOS BDT-model
   location, and 10k upstream IDEA/ALFA samples or private Z → bb.

## v5 regression (unchanged)

`config/studies/lbgamma_v5_production.yaml yields` reproduces the frozen v5 numbers exactly:
signal 328,223.1768 (140,222 raw), Zbb 91,001.5400 (15), Zcc 12,361.5036 (3), Zss 5,341.4721 (1),
Λη 22,707.7462 (53,934), Λπ⁰ 179.3286 (99,853), conservative FoM 490.5904, FoM with feed-down
478.5094. Output:
`outputs/studies/lbgamma_v5_production_20261007/yields/lambda3_arm_narrow.json`.
