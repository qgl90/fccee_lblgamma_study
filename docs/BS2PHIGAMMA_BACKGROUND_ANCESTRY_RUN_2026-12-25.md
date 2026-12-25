# Bs→φγ: b-hadron origin of the selected background (run instructions)

2026-12-25. For the PI. Prepared and tested on invented events only. **Not run on the central sample.**

## Question

Which selected background can fake S or C? Only a Bs decay with a final state shared by Bs and anti-Bs. The stored labels
give the direct parents of the tracks and photon (φ, π⁰, η), not the b hadron, so they cannot answer this.

## What it does

`studies/phigamma/background_ancestry.py` takes the candidates of the frozen BDT (no decay length, plus shape, 90% signal, ±208 MeV),
goes back to the central event and follows the three daughters to their b hadron. For Bs decays it separates flavour-specific decays
from charm pairs, charmonium, Ds K and self-conjugate charmless decays. It does not reconstruct or select anything again.
It stops if an input file is not identified, or if the stored parent does not match the event.

## Run (lxplus, in the uproot environment)

Together with the φη and φπ⁰ study: [one list of commands](BS2PHIGAMMA_NEUTRAL_VETO_RUN_2026-12-25.md#run-lxplus-from-the-repository).

```
D=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bs2phigamma_v7_zbb_full_20261224/bdt_v1_candidates
python studies/phigamma/background_ancestry.py --zbb $D/zbb_part?.npz --max 20 --out /tmp/test.json      # test first
python studies/phigamma/background_ancestry.py --zbb $D/zbb_part?.npz --out docs/data/bs2phigamma_background_ancestry.json
```

About 1,050 candidates, one central event read for each. Check the file names in `$D` first.

## Limits

- Reference detector and Z→bb̄ only.
- The rare decays Bs→φη and φπ⁰ have the generator's branching fractions, and only a few are expected (about 2 φη in the window for
  B = 1×10⁻⁶). Their rate must come from measurement or theory and their efficiency from dedicated samples.
