# B+ -> l+ nu gamma: 1k FEI-like hadronic-tag pilot

**Question.** How often can the opposite B in a Z -> b bbar event be
reconstructed as a hadronic B- tag, and does the reconstructed missing
momentum reproduce the generator neutrino?

This is a **pilot**, not the final full-event interpretation (FEI). It measures
the tag fraction and exposes the mode/purity problem before a larger production
or an MVA tag is justified.

## Inputs and command

- Signal: the v2 forced phase-space samples
  `outputs/studies/bplus_lnugamma_phsp_pilot_v2/stage0/bplus2enugamma_phsp/chunks/*.root`
  and `.../bplus2munugamma_phsp/chunks/*.root`, 500 events each.
- Background: the central Winter2023 IDEA `p8_ee_Zbb_ecm91` file
  `events_000083138.root`, first 1000 events.
- Candidate code: `studies/bplus_lnugamma/fei_tag_pilot.py`.
- Output: `outputs/studies/bplus_lnugamma/fei_tag_pilot_1k/`.

```bash
python3 studies/bplus_lnugamma/fei_tag_pilot.py \
  --max-events 1000 \
  --out-dir outputs/studies/bplus_lnugamma/fei_tag_pilot_1k
```

Truth is read through `MCRecoAssociations` **after** candidate building. It
never enters a track, photon, D0, D*0, rho, or B candidate selection.

## Candidate graph

The pilot reconstructs the charge-conjugate B- tag:

- `D0 -> K pi`, `K K`, `pi pi`, and `K pi pi0`;
- `D*0 -> D0 gamma` and `D0 pi0`;
- `rho- -> pi- pi0`;
- `B- -> D0 pi-`, `D*0 pi-`, `D0 rho-`, `D*0 rho-`.

There is no hadron PID in the Delphes EDM4hep file. The K/pi (and K K / pi pi)
hypotheses are therefore tried explicitly. There is no vertex fit and no
displacement requirement. The candidate windows are deliberately loose:
|D0 - 1.86484| < 60 MeV, |pi0 - 0.13498| < 25 MeV,
0.115 < m(D0 gamma/pi0) - m(D0) < 0.175 GeV, 0.55 < m(pi- pi0) < 0.95 GeV,
and |m(tag) - 5.27934| < 0.30 GeV.

Truth-matched means every associated daughter of the candidate points to the
same true B- (`PDG = -521`). A candidate that contains an unassociated daughter
is not called truth-matched.

## Results

### Event and tag accounting

| Sample | Events | Events with true B- | Truth-matched B- tag | Truth tag fraction per B- | 95% Wilson interval |
|---|---:|---:|---:|---:|---:|
| signal e | 500 | 336 | 2 | 0.60% | 0.16-2.14% |
| signal mu | 500 | 312 | 1 | 0.32% | 0.06-1.79% |
| Z -> bb | 1000 | 436 | 4 | 0.92% | 0.36-2.33% |

The loose candidate builder finds a B-mass candidate in 85-96% of all events,
but those candidates are overwhelmingly combinatorial:
| Sample | Candidate-level truth purity | 95% interval |
|---|---:|---:|
| signal e | 0.028% | 0.010-0.084% |
| signal mu | 0.019% | 0.005-0.068% |
| Z -> bb | 0.029% | 0.015-0.056% |

**Do not call the 85-96% number a tag efficiency.** It is the rate at which a
loose four-particle combination falls in the B mass window. The measured
truth-matched tag efficiency is **0.3-0.9% per B- event** in this pilot, with a
95% upper bound of **1.8-2.3%**. The 1k sample cannot distinguish the three
samples; the statistical uncertainty is larger than the differences.

This result already answers the planning question: **10% of events is not
supported**. Even the ideal summed branching fraction of the four clean tag
modes is 3.3% (5.4% if the two a1 modes are added), before any detector
efficiency. A 10% tag fraction would require a much broader FEI menu and much
higher reconstruction efficiency than this pilot demonstrates.

### Tag mass and missing-mass closure

The tag mass resolution is only indicative because only 1-4 truth-matched tags
survive per sample:

| Sample | Truth tags | m(tag) - m(B-) median | 68% interval |
|---|---:|---:|---:|
| signal e | 2 | -52 MeV | 60 MeV |
| signal mu | 1 | +106 MeV | not measurable |
| Z -> bb | 4 | -6 MeV | 72 MeV |

The event-level missing-momentum closure, using all reconstructed particles and
the generator neutrino sum, is:

| Sample | median(E_miss - E_nu^true) | 68% interval | median(\|p_miss - p_nu^true\|) | 68% interval |
|---|---:|---:|---:|---:|
| signal e | +0.265 GeV | 1.84 GeV | 0.599 GeV | 1.18 GeV |
| signal mu | +0.230 GeV | 1.77 GeV | 0.636 GeV | 1.37 GeV |
| Z -> bb | +0.289 GeV | 2.37 GeV | 0.731 GeV | 1.57 GeV |

The closure has a positive median and long tails: visible-energy losses,
neutral reconstruction, and the use of `sqrt(s)` as the beam-energy reference.
The naive `m_miss = sqrt(E_miss^2 - |p_miss|^2)` is therefore **not** a
neutrino-mass resolution; the `E_miss` and `p_miss` differences above are the
honest closure variables. The distributions are in
`plots/*_missing_closure.png`.

## Why the full-event tag is hard here

1. **The opposite b is not always a B-.** In the forced signal, 336/500 (e) and
   312/500 (mu) events contain a true B-; the other events have a B0, Bs,
   baryon, or additional b hadrons.
2. **The D0 decay menu is incomplete.** The largest true D0 modes in this
   sample are `K pi pi0`, `K pi pi pi`, `K0 pi pi`, and modes with missing
   neutrals. The pilot covers `K pi`, `K K`, `pi pi`, and `K pi pi0`; it cannot
   reconstruct D0 modes with K0, extra pi0, or missing neutrals.
3. **No PID.** All mass hypotheses are tried, so the D0 and B candidates are
   combinatorial. The candidate purity is at the 10^-4 level.
4. **No vertex or displacement selection.** A real FEI uses D0/D* flight
   significance, track impact parameters, and a multivariate tag probability.
5. **Strict truth matching.** A candidate with one unassociated daughter is
   labelled fake. Merged photons and neutral losses reduce the truth-matched
   efficiency.

The low truth-matched fraction is therefore a statement about **this minimal
candidate graph**, not about the ultimate FCC-ee FEI. A full FEI with many D
modes, vertexing, PID, and a tag BDT can approach the 3.3-5.4% branching-
fraction ceiling, but that requires a separate implementation.

## Limitations

- 1k events per sample; 1-4 truth tags. The quoted intervals are statistical
  only.
- No D0 -> K pi pi pi, no K0 reconstruction, no D0 -> K pi pi0 pi0, no a1
  modes, no inclusive tag.
- No PID, no vertex fit, no D0/D* flight significance, no BDT tag probability.
- The signal sample is forced phase space; the photon spectrum is not the
  physical form-factor spectrum.
- The Z -> bb sample is 1000 events from one central file, not a full
  luminosity sample.
- Missing-mass closure uses reconstructed visible particles and `sqrt(s)`; the
  missing-energy resolution is not unfolded.

## Decision and next step

The pilot establishes that a cut-based FEI-like tag with this mode list gives a
truth-matched B- tag fraction of **O(1%)**, not 10%, and that the loose
candidate rate is fake-dominated. The next defensible step is a **full FEI
menu plus vertexing and a tag BDT**, validated on at least 10k Z -> bb events,
before using any tag efficiency in a B+ -> l nu gamma fit. A larger tag sample
is also required to measure the tag mass resolution and the missing-mass
closure in the tagged subsample.

## Files

- `studies/bplus_lnugamma/fei_tag_pilot.py`
- `studies/bplus_lnugamma/test_fei_tag_pilot.py`
- `outputs/studies/bplus_lnugamma/fei_tag_pilot_1k/summary.json`
- `outputs/studies/bplus_lnugamma/fei_tag_pilot_1k/manifest.json`
- `outputs/studies/bplus_lnugamma/fei_tag_pilot_1k/*_events.csv`
- `outputs/studies/bplus_lnugamma/fei_tag_pilot_1k/*_tag_candidates.csv`
- `outputs/studies/bplus_lnugamma/fei_tag_pilot_1k/plots/`

## Checks

- `python3 -m pytest -q studies/bplus_lnugamma/test_fei_tag_pilot.py`:
  **7 passed**.
- `python3 -m py_compile studies/bplus_lnugamma/fei_tag_pilot.py`: clean.
- `git diff --check`: clean.
