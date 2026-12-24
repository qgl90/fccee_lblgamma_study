# Code review of 23–24 December 2026: fixes and corrected numbers

Status: for PI review. Frozen files are unchanged; corrected results are new files dated 2026-12-24.

## Question

The review of the branch listed 16 possible problems. Which are real, and do they change a published number?

## Answer

All 16 are real. 15 are fixed; the photon order in γγ is fixed in a new configuration that is not in use yet, because its BDT
must be retrained. Λb→Λγ, φγ, K*γ and μμγ numbers do not change. B⁺→ℓνγ changes. The γγ reach is redone, but its shift is
within the statistics of the simulated background:

| Result | Before | Now | Cause |
|---|---|---|---|
| B⁰→γγ significance, SM rate, with veto | 6.33 reference, 5.70 CLD, 30.06 crystal, 40.22 best | 6.41, 5.65, 29.90, 40.00 | light-flavour BDT training events removed from the background |
| B⁺→ℓνγ rate error, background shapes known exactly | 2.68% (e), 2.20% (μ) | **3.17% (e), 2.28% (μ)** | exclusive backgrounds selected as the central sample |
| same, with the statistics of today's simulation | 113%, 87% | 115%, 88% | same |
| B⁺→ℓνγ toy pull widths | 0.40, 0.35 | 1.00, 0.99 | errors, constraints and minimiser of the toy fit |

## Findings that change numbers

**γγ reach used BDT training events** (`studies/calo_designs/gg_sm_reach.py`). The all-flavour BDT was trained on half of
the Z→cc̄/ss̄/ud events, and the same events were used for the background. Now only the other half is used, with twice the
weight. Same candidates, cuts, veto and model otherwise. All 11 designs change by less than 1.5%.
**This is not evidence of a training bias.** Very few light-flavour events survive the cut: 8 before and 3 now for the reference
(next to 807 Z→bb̄), 3 and 2 for the crystal and best designs. Up or down is chance; the method is now right. The best cut for
CLD moves from 0.9999 to 0.9998 for the same reason. `docs/data/gg_sm_reach_20261224.json`; the π⁰π⁰ tables were redone with it
(`gg_pi0pi0_{rejection,requirement}_20261224.json`). `--zqq-split all` reproduces the earlier numbers.
Not redone: the studies of 12–18 December built on `gg_sm_reach_20261212.json` (b tagging, flavour ratio, systematics).
The same problem applies there; the effect is expected to be of similar size.

**B⁺→ℓνγ exclusive backgrounds** (`studies/bplus_lnugamma/exclusive_background_templates.py`). The central Z→bb̄ sample picks
one candidate per event after the hemisphere and b-tag requirements only. The exclusive samples were cut harder before
that choice, and one event could enter both the signal and the control region. With the same rule for both:

| Mode | Tight events / generated, before → now | Expected tight yield, before → now |
|---|---|---|
| π⁰ℓν | 116 → 237 / 50,000 | 130,000 → 266,000 |
| ηℓν | 56 → 122 / 50,000 | 28,000 → 61,000 |
| D⁰ℓν | 5 → 5 / 100,000 | 796,000 → 796,000 |
| D*⁰ℓν | 0 → 1 / 100,000 | 0 → 398,000 (95% limit 1.89 million; not in the fit) |

The λ_B fit that uses these errors changes by at most 0.01 percentage points and was not replaced.

**B⁺→ℓνγ toy fit** (`toy_fit_charged.py`). Three faults: the error definition was that of a χ² although the function is
−ln L (errors too large by √2); the external constraints did not fluctuate in the toys; and Minuit stopped before the minimum,
because its tolerance was scaled with the likelihood. The fit is now solved exactly. 1,000 toys give pull widths 1.00 and 0.99
and means −0.05 and −0.02. The toy errors, 3.17% and 2.27%, now agree with the direct calculation.

**γγ toy fit** (`gg_toy_fit.py`). When the B⁰ yield was at zero, the other yields could stop short of their best values.
Old and new code on the same 500 toys (corrected candidates of 12 December): every median is identical; limits of single
toys fall by up to 12%, and the lower edge of the 68% limit band by 0.5%. The old limits were on the safe side. The published
`gg_toy_fit_20261212.json` was **not redone**: its candidate file no longer exists. The medians it quotes are not expected to move.

**Filtered Z→bb̄ count** (`gg_zbb_filtered_collect.py`). `events_with_candidates` in `gg_zbb_filtered_20261218.json` is 220,
which is the number of jobs. The number of events is **223,764**. No result uses this field.

## Photon order in γγ

`photon1` was documented as the more energetic photon but follows the input order. In existing tuples it is the softer one for
6–7% of signal and 21% of Z→bb̄ candidates. The BDT was trained and applied with the same order, so the published reach is
consistent, but not optimal. The new config `config/b2gammagamma_reco_v7_calo.json` orders the photons; v6 is unchanged.
On 1,000 signal and 1,000 Z→bb̄ events, v7 gives the same events, candidates and masses as v6, and only photon-1/photon-2
quantities differ. **A BDT must be retrained before v7 is used.** The proposed preselection
(`config/gg_preselection_v1.json`, not in use) sets separate limits for the two photons and should be rescanned with v7.

## Fixes without effect on results

| Where | Problem | Now |
|---|---|---|
| `scripts/fccstudy.py` | preparing one sample erased the job records of the others | records are kept; run and submit act on the chosen samples only |
| `scripts/fccstudy.py yields` | a missing background was skipped and the figure of merit still given | no totals; the missing samples are named |
| `tools/lxplus_htcondor/lxhtc.py` | a failed `condor_q` looked like an empty queue, so jobs could be submitted twice | stops with an error |
| `tools/lxplus_htcondor/lxhtc.py` | a failed submission lost the job states | states are restored |
| `scripts/produce_chunk.sh` | a finished chunk was reused even if the decay file or a card had changed | file contents and stack are compared with the log |
| `scripts/produce_chunk.sh` | studies with the same sample name shared one Pythia card | one card per attempt |
| `scripts/condor_v5_stage2_worker.sh`, `scripts/stage1_v5_job.sh` | EOS server fixed to LHCb | chosen from the path |
| `rootfit_mh/studies/run_fccee_toys.sh` | toys of an earlier run were merged into the result | refuses a directory that holds toys |
| `studies/reconstruction/v5_stage2_tables.py` | cached tables kept old event weights | weight computed on every load |
| `calo_container_emulation.h`, `calo_emulation.h` | photon merging used a fixed calorimeter radius | uses the radius of the design. Only the two card-closure designs (2200 mm) differ from the default; their closure of 18 December was not redone |

Chunks whose log has no file checksums (made before the checksums were introduced) are refused instead of reused.

## Checks

- Λγ, K*γ, μμγ, γγ (two configs) and φγ signal, K*γ and Z→bb̄ background, up to 1,000 events each: every branch identical to the
  frozen outputs.
- `config/studies/lbgamma_v5_production.yaml yields` gives S = 328,223 and figure of merit 490.59, as published.
- New tests: `scripts/test_batch_safety.py`, `studies/reconstruction/test_v5_yield_bookkeeping.py`,
  `studies/bplus_lnugamma/test_toy_fit_charged.py`,
  `studies/calo_designs/test_gg_fit_bound.py`.

## Limitations

The γγ signal events are still not separated from those used in the BDT training. The B⁺→ℓνγ numbers with exact background shapes are a best case: 1 to 5 simulated events carry the D⁰ and D*⁰ shapes in the
tight region. The γγ background still uses the photon response of the reference detector in every design.

## Proposed next step

Retrain the γγ BDT with ordered photons when the next γγ samples are made. PI decision.

## Commands

```bash
C=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_flavour_reach_20261212/cands.parquet
# --designs takes one or several names; the published file is the merge of one run per design
myenv/run python studies/calo_designs/gg_sm_reach.py analyze --cands $C --out docs/data/gg_sm_reach_20261224.json
myenv/run python studies/calo_designs/gg_pi0pi0_rejection.py --cands $C --reach docs/data/gg_sm_reach_20261224.json \
  --out docs/data/gg_pi0pi0_rejection_20261224.json --fig /tmp/rejection.png
myenv/run python studies/calo_designs/gg_pi0pi0_requirement.py --cands $C --reach docs/data/gg_sm_reach_20261224.json \
  --rejection docs/data/gg_pi0pi0_rejection_20261224.json --out docs/data/gg_pi0pi0_requirement_20261224.json

D=docs/data; B=studies/bplus_lnugamma; T=$D/bplus_lnugamma_exclusive_highstat_templates_20261224.json
myenv/bin/python $B/exclusive_background_templates.py --out $T
myenv/bin/python $B/exclusive_highstat_summary.py --templates $T --out $D/bplus_lnugamma_exclusive_highstat_20261224.json \
  --figure $D/bplus_lnugamma_exclusive_highstat_scores_20261224.png
myenv/bin/python $B/fit_charged_with_exclusive.py --exclusive $T --exclusive-summary $D/bplus_lnugamma_exclusive_highstat_20261224.json \
  --out $D/bplus_lnugamma_combined_fit_20261224.json
myenv/bin/python $B/toy_fit_charged.py --exclusive $T --toys 1000 --out $D/bplus_lnugamma_toy_fit_20261224.json \
  --figure $D/bplus_lnugamma_toy_fit_20261224.png
```
