# B0/B_s -> gamma gamma: all-flavour BDT and BF-ratio precision

Presentation-only deck, 12 December 2026. It documents the **current frozen
2026-12-12 all-flavour reference** and supplements the historical
`presentations/b0_gammagamma_feasibility_20261211` review.

## What is new

- Retrained XGBoost model on signal plus **all four** Z -> qqbar flavours
  (Zbb, Zcc, Zss, Zud), with equal total training weight per flavour.
- Five `gg_ft_*` scores describe the candidate jet and five describe the
  other jet (normally the opposite hemisphere). No candidate mass or
  mass-reconstructing pair enters the model.
- The reference BDT cut is optimized per design for sigma(ln(Bs/B0)) on the
  physical Z cocktail among cuts with Z(B0) >= 5; otherwise the
  maximum-significance cut is used and the B0 result is a limit.
- BF-ratio and LCDA inverse-moment projection from the Fisher covariance of
  the two signal strengths.

## Working-point numbers

The table is the vetoed `pi0_0p2_eta_1p0` working point. All values are
expected Asimov sensitivities, not data.

| design | best BDT | Z(B0) no veto | Z(B0) veto | sigma(B0)/B0 | sigma(Bs)/Bs | sigma(R)/R | sigma(r_lambda)/r_lambda | regime |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| nominal | 0.9995 | 3.96 | 6.20 | 16.2% | 2.59% | 20.6% | 10.3% | precision with veto |
| IDEA towers | 0.9995 | 3.99 | 6.24 | 16.0% | 2.55% | 20.5% | 10.2% | precision with veto |
| IDEA crystal | 0.9998 | 17.14 | 29.21 | 3.6% | 0.77% | 10.0% | 5.0% | precision |
| CLD | 0.9999 | 3.32 | 5.56 | 18.0% | 2.81% | 22.5% | 11.3% | precision with veto |
| ALLEGRO | 0.9998 | 7.84 | 12.92 | 7.8% | 1.34% | 12.7% | 6.4% | precision |
| GRAiNITA | 0.9998 | 11.41 | 18.82 | 5.4% | 1.00% | 11.0% | 5.5% | precision |
| best | 0.9998 | 22.07 | 38.99 | 2.8% | 0.69% | 9.6% | 4.8% | precision |

Without the veto at the same cuts, nominal IDEA, IDEA towers and CLD fall
below the 5σ discovery benchmark. The B⁰-absent expected upper limits are
6.66, 6.62 and 7.93 × 10⁻⁹, respectively (asymptotic).

## Provenance

- `docs/data/gg_flavour_bdt_20261212.json` - training, per-flavour efficiency and gain.
- `docs/data/gg_sm_reach_20261212.json` - frozen per-design precision reference and Asimov fit.
- `docs/data/gg_flavour_reach_20261212.json` - input cut scan and Fisher ratio error.
- `docs/data/gg_flavour_ratio_20261212.json` - BF and inverse-moment projection.
- `studies/mva/train_gg_flavour_bdt.py` - training.
- `studies/calo_designs/gg_sm_reach.py` - score collection and reach scan.
- `studies/calo_designs/gg_flavour_ratio.py` - ratio projection.
- Model: `/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_flavour_bdt_20261212/model`.

Figures copied from the study outputs:

| Source | SHA-256 |
|---|---|
| `studies/mva/figures/gg_flavour_bdt_20261212.png` | `14b9366b0a50a4073264c2de98c6a57d67ad525963adb2ffab2887faeda929f3` |
| `studies/calo_designs/figures/gg_flavour_reach_20261212.png` | `b34feb4ff67f30f3f084588c3a6514ec6be4215c5edb3486ecc62ef8e0c04dee` |
| `studies/calo_designs/figures/gg_flavour_ratio_20261212.png` | `816f9a172fafa7cfa5e654b5ed7ce8ad8240374ce007092adf3b71fcc8bfb778` |

Frozen reach JSON SHA-256: `f2c769802c93602aead31c384ccb2102ae885e7df27243c939dd78a84c1ce194`.
XGBoost `model.json` SHA-256: `8c1802175bd9748397ac7ed250efce2e76b863877097263ac5913449cc135321`.
Collection, fit and figure commands are in the
[study note](../../docs/GG_B0_BS_GAMMAGAMMA_STUDY.md#8-reproduction-and-provenance).

## Build

```bash
bash presentations/b0_gammagamma_flavour_20261212/build.sh
```

## Claim boundary

The ROC is from an event-hash-disjoint test split. The reach reuses training
events for Zcc/Zss/Zud, does not hold out signal and does not propagate the
uncertainty of zero or sparse MC survivors. The Zcc/Zss/Zud samples already
passed the old storage cut. No data/MC tag scale factor, tag-veto correlation,
background-shape systematic, detector nuisance or theory nuisance is included.
The leading-power R = 33.80 r_lambda^2 relation has 10-20% subleading
corrections (a 5-10% scale on r_lambda).
