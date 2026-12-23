# Λb → Λγ: per-design signal, feed-down and expected background

**Date:** 2026-12-14  
**Question:** with the completed v3 100k Λb campaign, does a different calorimeter
design reduce the expected background in the v5 Λb → Λγ selection, as well as
sharpen the signal peak?

**Short answer:** the signal peak is much cleaner (84 → 19 MeV IQR/1.35), but a
lower *expected background level* is **not** demonstrated by the present
selection. The Λπ0 feed-down falls with fine segmentation, while the Λη
feed-down — the dominant feed-down — is not reduced, and the Z→qq term is still
the frozen nominal value rather than a per-design reprocessing.

## Inputs and method

- Stage-2 v3 campaign: `lbgamma_v5_calo_v3_100k`, 10 chunks × 100k generated
  events for `signal_physics`, `lambda_pi0`, `lambda_eta`.
- Common v5 selection `lambda3_arm_narrow`, BDT score > 0.9968377223398316,
  `5.4 < m(pπγ) < 5.9` GeV. **No π0/η veto is applied.**
- Signal: truth-matched candidates, frozen test partition, weights divided by
  the test-partition fraction, as in `scripts/fccstudy.py yields`.
- Feed-downs: all candidates after the same selection; expected yields use the
  production normalisation (forced Λb → Λπ0/η samples).
- Only `lb_mass_calo_*` changes with the design; the candidate selection and BDT
  are the nominal ones.
- The signal/feed-down design-dependent numbers are measured here. The
  Z→bb/cc/ss column is copied from the frozen nominal production
  (`outputs/studies/lbgamma_v5_production_20261007/yields/lambda3_arm_narrow.json`);
  **there is no design-dependent Z→qq v3 Stage-2 campaign**.

## Expected yields in 5.4–5.9 GeV

| design | S | Λη | Λπ0 | feed-down / S | Z→qq (nominal) | B total | S/B | σ(m) [MeV] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Delphes IDEA (nominal) | 326,200 | 23,022 | 180 | 7.1% | 108,705 | 131,907 | 2.47 | 84 |
| IDEA towers, emulated | 326,716 | 23,447 | 177 | 7.2% | 108,705 | 132,328 | 2.47 | 84 |
| IDEA crystal, 10 mm | 332,837 | 23,266 | 112 | 7.0% | 108,705 | 132,082 | 2.52 | 26 |
| CLD Si-W, 5 mm | 317,546 | 23,540 | 111 | 7.4% | 108,705 | 132,355 | 2.40 | 100 |
| ALLEGRO LAr, 5 mm | 331,571 | 23,068 | 111 | 7.0% | 108,705 | 131,884 | 2.51 | 53 |
| GRAiNITA, 10 mm | 332,860 | 23,274 | 116 | 7.0% | 108,705 | 132,095 | 2.52 | 44 |
| best case, 5 mm | 332,837 | 23,384 | 112 | 7.1% | 108,705 | 132,200 | 2.52 | 19 |

Expected Asimov yields at N_Z = 6×10¹². The v3 signal campaign gives 326,200
versus 328,223 in the frozen production (−0.6%, different campaign); the
feed-downs close to the frozen values (Λη 23,022 vs 22,708; Λπ0 180 vs 179).

## What the design changes

- Signal width: **84 MeV (nominal) → 26 MeV (IDEA crystal) → 19 MeV (best)**;
  CLD is 100 MeV, ALLEGRO 53 MeV, GRAiNITA 44 MeV.
- Λπ0 feed-down: 180 → 111–116 for the high-resolution designs.
- Λη feed-down: 23,022 → 23,068–23,540; no reduction.
- Λη is broad (IQR/1.35 ≈ 324 MeV, median 5.19 GeV); its high-mass tail enters
  the 5.4–5.9 GeV window. Λπ0 is also broad (≈360 MeV) and moves from median
  5.31 GeV (nominal) to 5.20 GeV with fine segmentation.
- The total background at fixed selection changes by only +0.1–0.3% among these
  designs. **The cleaner peak is real; the lower background is not yet proven.**

### Design-aware π0/η veto

The v3 Stage-2 files contain the per-design veto mass. Applying the nominal
20 MeV π0 and 50 MeV η windows (pass if outside both) reduces the feed-down only
modestly:

| design | feed-down pre-veto | feed-down post-veto | change | signal loss | B total post-veto | S/B post-veto |
|---|---:|---:|---:|---:|---:|---:|
| IDEA crystal | 23,378 | 21,966 | −6.0% | 0.05% | 130,670 | 2.55 |
| CLD | 23,651 | 21,528 | −9.0% | 0.05% | 130,233 | 2.44 |
| ALLEGRO | 23,179 | 21,481 | −7.3% | 0.04% | 130,185 | 2.55 |
| GRAiNITA | 23,391 | 21,825 | −6.7% | 0.04% | 130,530 | 2.55 |
| best | 23,496 | 22,096 | −6.0% | 0.05% | 130,801 | 2.54 |

The veto removes only 6–9% of the feed-down: the Λη partner is often not
reconstructed or not resolved into a separate veto pair. The total background
changes by about 1%; this is **not** the background reduction the design would
need to deliver. The nominal post-veto row is not quoted because the nominal
Stage-2 file has no un-emulated veto branch; the high-resolution rows are the
relevant comparison.

## Limitations

1. Z→bb/cc/ss is not reprocessed per design in this campaign; its design
   dependence and the effect of the mass window are missing.
2. No design-aware π0/η veto is applied; the measured Λη feed-down is the
   pre-veto contamination.
3. Feed-downs use the forced samples and all candidates; no data/MC scale
   factor or alternative branching-fraction scenario is applied.
4. Statistical only: the v3 campaign is 100k generated per sample; the quoted
   yields are expectations, not observations.

## Next steps

1. Run the design-aware π0/η veto and report the post-veto Λη/Λπ0 yields.
2. Run a per-design Z→qq Stage-2 sample (or a documented reweighting) before
   comparing total background levels.
3. Feed the resulting signal/feed-down shapes into the v5 αγ toys; the present
   per-design toy scan already gives σ(αγ) = 4.08–4.42×10⁻³ and is not yet
   re-run with the new feed-down yields.

## Provenance

- Data: `docs/data/lb_calo_v3_design_yields_20261214.json`
- Producer: `studies/calo_designs/lb_design_yields.py`
- Figure: `presentations/calo_designs_v3_20261206/figures/lb_design_feeddowns_20261214.png`
- Stage-2 input: `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/lbgamma_v5_calo_v3_100k/stage2`
- Command: `myenv/bin/python studies/calo_designs/lb_design_yields.py --workers 8`
