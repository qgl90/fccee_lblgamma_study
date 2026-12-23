# B0/Bs -> γγ staged workflow checkpoint (2026-12-18)

## Question and checkpoint

Cleanly separate the B0/Bs -> γγ workflow before retraining: freeze the
calorimeter layouts, freeze one Stage-1 processing contract that actually
rebuilds the photon containers, propose a truth-blind rectangular
preselection, and show the measured efficiency/rejection before a production
rerun.

Status: **Stage-1 v6 and calorimeter table are implemented and validated on
1,000-event samples. The rectangular preselection is a proposed v1 for PI
review; the production rerun and BDT retraining have not been launched.**
Existing frozen 2026-12-12 reach outputs are unchanged.

## 1. Frozen calorimeter layouts

Frozen table: `config/gg_calo_designs_frozen_20261218.json` (six primary
layouts; source `config/calo_designs_v3.json`).

| layout | stochastic \(a\) | constant \(c\) | electronics | photon angle | merge | threshold | source / status |
|---|---:|---:|---:|---|---|---:|---|
| `idea_delphes` | 3.0% | 0.5% | 0.2% | Delphes card | 0.02 ηφ tower | 2.0 GeV | reference; central winter2023 IDEA |
| `idea_crystal` | 3.0% | 0.5% | 0.2% | upstream IDEA \(a,b,c=(0.78,0.68,0.07)\) mrad | 10 mm distance | 2.0 GeV | upstream IDEA angular model; 1×1 cm² crystal merge indicative |
| `cld` | 15.0% | 0.5% | 0.2% | \(a,b,c=(2,1,0.3)\) mrad | 5 mm distance | 2.0 GeV | stochastic from arXiv:1911.12230; angular term is an assumption |
| `allegro` | 7.5% | 0.5% | 0.2% | \(a,b,c=(2,1,0.3)\) mrad | 5 mm distance | 2.0 GeV | stochastic from FCC FSR Vol. 1 arXiv:2505.00272; angular term is an assumption |
| `grainita` | 1.7% | 1.5% | 0.0% | ALFA card \(a,b,c=(0.8,0.52,0.15)\) mrad | 0.01 ηφ tower | 2.0 GeV | ALFA-card target, not a demonstrated full-calorimeter result |
| `best` | 1.5% | 0.5% | 0.2% | \(a,b,c=(0.8,0.6,0.1)\) mrad | 5 mm distance | 2.0 GeV | idealised benchmark |

Angle convention: \(\sigma_\theta =
10^{-3}\sqrt{a^2/E+b^2/E^2+c^2}\) rad, with \(E\) in GeV and \(a,b,c\) in
mrad. `constant` and `electronics` are kept separate in the config. The
CLD/ALLEGRO angular bands (`*_ang0p8`, `*_ang4`) remain systematic checks, not
additional primary layouts. The 0.2 GeV ALFA card threshold is a card-closure
control only; production uses the fixed-card 2.0 GeV photon input.

Emulation contract (`analysis/studies/calo_container_emulation.h`): one
fixed-card input sample, one truth-based rebuilt ECAL container per design.
The rebuilt photon collection is exposed as

`ReconstructedParticles_<design>`, `SelectedPhotons_<design>`,
`AssocReco_<design>`, `AssocMC_<design>` and pointing arrays.

Candidate building, thrust, pointing and MVA isolation/hemisphere features
read the scenario collection. Tracking, vertices, flavour-tag inputs and
neutral-hadron response remain from the input card; electron bremsstrahlung
and electron momentum scale are not re-emulated. See
`docs/CALO_CONTAINER_EMULATION_2026-12-17.md` for the closure tests.

## 2. Frozen Stage-1 v6 processing

New configs:
- `config/b2gammagamma_reco_v6_container.json` (Bs twin, truth parent 531)
- `config/bd2gammagamma_reco_v6_container.json` (B0 twin, truth parent 511)

Stage-1 module remains `analysis/studies/analysis_preselection_b2gammagamma.py`;
`analysis/studies/b2gammagamma_reco.py` now accepts a single frozen
`container_design` from `GG_CONTAINER_DESIGN` (or config) and an optional
`preselection_config`. It is mutually exclusive with the legacy candidate-level
`calo_designs` mass smearing. The legacy 2026-12-12 outputs remain untouched.

Processing order per event:
1. read the fixed-card EDM4hep collections;
2. rebuild one scenario ECAL container from truth (`calo_container_emulation`);
3. build diphoton candidates and thrust on the rebuilt collection;
4. attach truth labels after candidate building (labels never enter cuts);
5. attach pointing and MVA features using the rebuilt particles;
6. evaluate the truth-blind preselection mask; keep events with any passing
   candidate and preserve all candidates with `gg_presel_pass` (`0/1`);
7. write `gg_container_design_id` (index in the frozen six-row table) and the
   usual candidate branches.

Example bounded check:
```bash
export LB_RECO_CONFIG="$PWD/config/bd2gammagamma_reco_v6_container.json"
export GG_CONTAINER_DESIGN=idea_delphes
export LB_STAGE1_MODULE="$PWD/analysis/studies/analysis_preselection_b2gammagamma.py"
export STAGE1_INPUT_ENTRY=1
bash scripts/stage1_v5_job.sh bd2gammagamma 1000 <stage0-1k.edm4hep.root>
```

### Bounded validation (2026-12-18)

`docs/data/gg_stage1_v6_validation_20261218.json` records the observed counts.

| sample | input | events processed | events selected after container + preselection | visible candidates | truth matched (signal) | preselection-pass candidates |
|---|---|---:|---:|---:|---:|---:|
| B0 -> γγ | 1k IDEA pilot stage0 | 1,000 | 788 | 841 | 784 | 796 (all 784 matched pass) |
| Z -> bb | central `events_000083138.root` | 1,000 | 0 | 0 | — | 0 |
| B0 -> γγ, `idea_crystal` | 1k IDEA pilot stage0, 100-event check | 100 | 76 | 82 | — | 76 |

The Zbb zero is an MC statement on 1,000 events, not zero physical background:
the older nominal candidate-level 1k sample had 27 events / 34 candidates,
and the bounded all-flavour scan below gives ~0.29–0.30% candidate retention
(0.41–0.44% event retention) for Zbb. The production campaign must use the
full training slice; empty bins carry one-sided statistical bounds.

## 3. Proposed rectangular preselection (truth-blind)

Config: `config/gg_preselection_v1.json`. Status: **proposed for PI review**.
It is applied as an aligned candidate mask, not as a truth requirement.

| observable | cut |
|---|---:|
| reconstructed `gg_mass` (design-specific) | 4.6 ≤ m ≤ 6.0 GeV |
| leading photon energy | ≥ 8.0 GeV |
| subleading photon energy | ≥ 2.2 GeV |
| diphoton opening angle | ≤ 1.2 rad |
| Z-closure `gg_mva_delta_e` | ≥ −30.0 GeV |
| isolation energy around photon 1 | ≤ 10.0 GeV |
| isolation energy around photon 2 | ≤ 10.0 GeV |
| `gg_ft_B_other` (default) | disabled (`≥ −1`); preserves full BDT input |
| optional tag variant | `gg_ft_B_other ≥ 0.1` |

The mass window is the fit range (4.6–6.0 GeV), not a truth cut. The default
leaves flavour tagging to the retrained BDT; the optional tagged variant is
reported separately.

### Bounded efficiency and rejection

Script: `studies/calo_designs/gg_preselection_scan.py`; output:
`docs/data/gg_preselection_20261218.json`; figure:
`studies/calo_designs/figures/gg_preselection_20261218.png`.

Bounded sample: 5 signal chunks per B mode, 50 Zbb chunks and 10 chunks each
for Zcc/Zss/Zud from the existing all-flavour Stage1 outputs. Signal
efficiency is truth-matched candidate retention; background is all-candidate
retention. Design-specific mass columns `gg_mass_calo_<design>` are used; MVA
features are the existing nominal features. This is a review scan, not a
production closure.

| design | B0 signal cand | Bs signal cand | Zbb cand | Zcc cand | Zss cand | Zud cand |
|---|---:|---:|---:|---:|---:|---:|
| `idea_delphes` | 88.76% | 88.54% | 0.301% | 4.136% | 1.893% | 4.218% |
| `idea_crystal` | 88.76% | 88.54% | 0.290% | 4.105% | 1.787% | 4.062% |
| `cld` | 88.61% | 88.30% | 0.289% | 4.089% | 1.740% | 3.878% |
| `allegro` | 88.76% | 88.54% | 0.285% | 4.120% | 1.705% | 4.069% |
| `grainita` | 88.76% | 88.54% | 0.294% | 3.964% | 1.763% | 3.970% |
| `best` | 88.76% | 88.54% | 0.290% | 4.120% | 1.775% | 4.048% |

Optional tagged variant (`gg_ft_B_other ≥ 0.1`): B0 signal 86.2–86.4%;
Zbb 0.281–0.294%; Zcc 0.298–0.313%; Zss 0/8,506 inspected; Zud 0.043–0.057%.
Zero values are MC statements, not physical zeros. This variant is not the
default because the retrained BDT should receive the full tag distribution.
At the candidate-level this preselection rejects Zbb by ~330× (baseline) while
retaining ~88.7% of truth-matched signal.

**Caveat before production:** the bounded scan uses nominal MVA features;
the container-emulated per-design features must be rechecked on the 1k
validation sample after the PI signs off. The preselection is intentionally
symmetric across designs except for the design-specific reconstructed mass.

## 4. Next gates (not yet executed)

1. PI review of the six layouts, v6 Stage1 contract and proposed preselection.
2. After approval: rerun Stage1 v6 on the signal and training-slice samples
   (`GG_CONTAINER_DESIGN` one of the six) with `gg_presel_pass`; record
   generated/input events, Stage1-selected events and candidate counts.
3. Retrain the all-flavour BDT on preselected rows with event-level split
   preserved. Proposed added inputs beyond the frozen 25: `gg_opening_angle`,
   `gg_energy_asymmetry`, `gg_mva_b_p`, and pointing variables
   (`gg_pointing_valid`, `gg_pointing_opening_angle`, photon pointing
   \(\sigma_\theta,\sigma_\phi\) and reconstruction-angle columns), with
   `gg_mass`/`gg_mass_pointing` excluded from the classifier to avoid mass
   sculpting. Container diagnostics can be added only after a candidate-aligned
   definition is added.
4. Rebuild expected yields and reach only after the retrained model passes
   held-out validation, mass-shape checks and the existing background closure.

## Files added or changed

- `config/gg_calo_designs_frozen_20261218.json`
- `config/gg_preselection_v1.json`
- `config/b2gammagamma_reco_v6_container.json`
- `config/bd2gammagamma_reco_v6_container.json`
- `analysis/studies/b2gammagamma_preselection.h`
- `analysis/studies/b2gammagamma_reco.py`
- `analysis/studies/analysis_preselection_b2gammagamma.py`
- `scripts/fccstudy.py` (passes `GG_CONTAINER_DESIGN` / table env)
- `studies/calo_designs/gg_preselection_scan.py`
- `docs/data/gg_preselection_20261218.json`
- `docs/data/gg_stage1_v6_validation_20261218.json`
- `studies/calo_designs/figures/gg_preselection_20261218.png`
- `docs/GG_STAGE1_PRESELECTION_REVIEW_2026-12-18.md`
