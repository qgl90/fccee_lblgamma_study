# Bs→φγ: background from Z→cc̄, Z→ss̄ and Z→uū/dd̄ (prepared, not launched)

2026-12-25. For the PI. Fills the gap left by [BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md](BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md)
and [BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md](BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md): both count Z→bb̄ only and
assume that the tag of the other jet removes the rest.

## Question

How much charm and light-quark background passes the frozen φγ BDT, before and after the tag of the other jet?

## Run

- 10 million central events of each flavour, reference detector, preselection v7, BDT v1 at 90% signal. 300 jobs.
- About 55 core-hours and 0.5 GB, scaled from the 110 core-hours and 1 GB estimated for 60 million Z→bb̄ events.
- One detector design is enough: the BDT rejection was found to be the same in all designs within about 15%.

```
P=myenv/bin/python
# 1. test: 1,000 events per flavour, on this machine
$P scripts/fccstudy.py config/studies/bs2phigamma_v7_zqq_smoke.yaml stage1 local -j 1
# 2. production
$P scripts/fccstudy.py config/studies/bs2phigamma_v7_zqq_20261225.yaml stage1 submit --dry-run
$P scripts/fccstudy.py config/studies/bs2phigamma_v7_zqq_20261225.yaml stage1 submit
$P scripts/fccstudy.py config/studies/bs2phigamma_v7_zqq_20261225.yaml stage1 status
# 3. BDT, then the counts. The signal is scored again because the stored signal.npz has no jet tag.
E=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies; mkdir -p work/phig_qq
for z in zcc zss zud; do ls $E/bs2phigamma_v7_zqq_20261225/stage1/$z/chunk_*.root > work/phig_qq/$z.txt
  $P studies/phigamma/apply_phigamma_bdt.py --files work/phig_qq/$z.txt --out work/phig_qq/$z.npz; done
ls $E/bs2phigamma_v7_100k_20261224/stage1/bs2phigamma/chunk_*.root > work/phig_qq/signal.txt
$P studies/phigamma/apply_phigamma_bdt.py --files work/phig_qq/signal.txt --keep 0 --out work/phig_qq/signal.npz
$P studies/phigamma/light_flavour_background.py --signal work/phig_qq/signal.npz --zcc work/phig_qq/zcc.npz \
   --zss work/phig_qq/zss.npz --zud work/phig_qq/zud.npz --out docs/data/bs2phigamma_light_flavour_background.json
```

## Reading the result

- One surviving event is 3% (cc̄), 4% (ss̄) or 8% (uū/dd̄) of the φγ signal, before the tag.
- **Proposed gate:** if B/S from the three samples after the tag is below 0.1, keep Z→bb̄ as the only background and quote the
  number. Otherwise retrain the BDT with these flavours.
- The tag also costs signal: it kept 87% on the K*γ tuples. Compare that loss with the background it removes.

## Limits

- The BDT was trained against Z→bb̄ only, so its rejection of the other flavours is not optimised.
- The tag efficiency is measured on a looser BDT cut and multiplied in, assuming the two are independent.
- Not run here: the YAML files and the job list were checked with stand-in files, and the counting script with invented numbers.
