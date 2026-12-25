# Bs→φη and φπ⁰ under Bs→φγ, with a π⁰/η veto (run instructions)

2026-12-25. For the PI. Prepared and tested on invented events only. **Nothing was generated or run.**

## Question

Bs→φη and φπ⁰ are the background that can fake S: Bs and anti-Bs share the final state, and kaon identification does not remove them.
How many survive the selection in each calorimeter, how many does a π⁰/η veto remove, what does it cost in φγ, and which fake S is left?

It replaces two assumptions of the present estimate: that these decays pass the BDT like the signal, and that only ideal merging matters.

## Samples and cost

| Sample | Decays | Source |
|---|---|---|
| Bs→φη(→γγ) | 20,000 | new, `evtgen/Bs2PhiEta.dec` |
| Bs→φπ⁰(→γγ) | 10,000 | new, `evtgen/Bs2PhiPi0.dec` |
| Bs→φγ | 10,000 | existing files of `bs2phigamma_v7_100k_20261224` |

Each in three designs: reference (`idea_delphes`), `idea_crystal`, `cld`. About **5 core-hours**: 0.6 for generation (30 jobs) and 4 to 5 for
Stage 1 (120 one-core jobs of about 2 minutes). Scaled from earlier φγ and K*γ jobs, not measured; allow 10. The test takes about half an hour of one core.

## Run (lxplus, from the repository)

Both studies of the fake asymmetry, this one and the [origin of the selected background](BS2PHIGAMMA_BACKGROUND_ANCESTRY_RUN_2026-12-25.md).

```
P="env -u PYTHONPATH -u PYTHONHOME myenv/bin/python"
Y=config/studies/bs2phigamma_neutral_veto_20261225.yaml
O=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bs2phigamma_neutral_veto_20261225
D=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bs2phigamma_v7_zbb_full_20261224/bdt_v1_candidates

# 1. Test: 1,000 decays per sample
$P scripts/fccstudy.py $Y plan
$P scripts/fccstudy.py $Y stage0 local -j 2 --ids bs2phieta_chunk0 bs2phipi0_chunk0
$P scripts/fccstudy.py $Y stage1 local -j 3 --ids {bs2phieta,bs2phipi0,bs2phigamma}__{idea_delphes,idea_crystal,cld}_chunk0
$P studies/phigamma/neutral_veto.py --stage1 $O/stage1 --out /tmp/veto_test.json
$P studies/phigamma/background_ancestry.py --zbb $D/zbb_part?.npz --max 20 --out /tmp/ancestry_test.json

# 2. Full: submit stage1 only when all stage0 jobs are done (existing outputs are not made again)
$P scripts/fccstudy.py $Y stage0 submit
$P scripts/fccstudy.py $Y stage0 status
$P scripts/fccstudy.py $Y stage1 submit
$P scripts/fccstudy.py $Y stage1 status
$P studies/phigamma/neutral_veto.py --stage1 $O/stage1 --out docs/data/bs2phigamma_neutral_veto_20261225.json
$P studies/phigamma/background_ancestry.py --zbb $D/zbb_part?.npz --out docs/data/bs2phigamma_background_ancestry_20261225.json
```

**Check after the test**, before the full run: the EvtGen log accepts both decay files; φγ has a BDT efficiency near 0.89 in every design;
about 25 φη and 45 φπ⁰ per 1,000 in the crystal window before the BDT, times the reconstruction efficiency.

## What the analysis does

`studies/phigamma/neutral_veto.py` applies the frozen BDT (no decay length, plus shape, 90% signal), the mass window of each design (±63, ±222 or 224, ±255 MeV),
then rejects a candidate whose photon makes a π⁰ or η mass with another photon. Stage 1 already stores all photons above 0.2 GeV, so no shared
code changes. It scans the photon threshold and the two mass widths and keeps, per design, the veto with the smallest σ(S) ⊕ fake S.

- Efficiencies are per generated decay. Truth is read after the selection only.
- Fake S = rate relative to φγ times the S of the mode, for the central value and the top of the range of arXiv:0910.5237 (φη: B 1.0 to 4.2×10⁻⁶, S 0.21 to 0.83).
- The statistical error assumes that the veto removes no combinatorial background, which is pessimistic.
- The reconstruction differs from v7 only in the lower mass limit, 3.5 instead of 4.5 GeV. That keeps φ plus one photon of a symmetric π⁰, so that
  photon pairs closer than 25 mm can be merged offline, as a pessimistic case for the crystals and CLD.

## Tested here

Invented φγ, φη and φπ⁰ decays (20,000 each per design, all passing the BDT, one extra photon per event) in the Stage 1 format. The share in the
mass window agrees with an independent calculation (crystal / reference / CLD): φη 0.029 / 0.145 / 0.170 against 0.026 / 0.139 / 0.163; φπ⁰ 0.047 / 0.266 / 0.180
against 0.045 / 0.264 / 0.181. The job lists for both stages are created correctly.

In that test the veto leaves 34% / 18% / 16% of φη and lowers the largest fake S from 0.0014 / 0.0075 / 0.0082 to 0.0005 / 0.0017 / 0.0013.
**This is optimistic, not a result**: real events have many more photons, so the veto will cost more signal.

## Limits

- Not tested: the decay files in EvtGen, the Stage 1 job itself and the real BDT.
- Merging depends on distance only. Shower shape, which could reject merged π⁰, needs full simulation. The BDT efficiency of clusters merged offline is taken from φγ.
- The veto is chosen and measured on the same events. Only η→γγ is generated.
- The answer still scales with B and S of φη, which are theory. A measurement of φη itself would replace them.
