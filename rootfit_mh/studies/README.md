# Reference reproduction of the `rootfit_mh` mass–cos θp toy fit

This folder runs the supplied RooFit code **unchanged** and keeps its outputs.
Nothing in the parent `rootfit_mh/` files is edited, and the angular model is
not modified.

```bash
rootfit_mh/studies/run_reference_toy.sh                 # macro as written: one toy, nData = 2,000,000
rootfit_mh/studies/run_reference_toy.sh --ndata 20000 --out /tmp/...   # quick smoke test only
```

The runner copies the five originals under the names the macro expects (the
supplied copies carried a ` (1)` suffix; renamed 2026-11-11), compiles `dGoverdctPSigPdf.cxx` with
ACLiC, and runs `Lb2LGamma()` in Key4hep ROOT 6.28/10. The default output is
`output/reference_toy/`. `manifest.txt` records the input and output SHA-256
values, any `--ndata` override, the run time, and the ROOT version.
`Toys_Results.txt.gz` is the generated toy dataset.

## What the code does

Observables: `mB` (m(Λγ), 4700–6500 MeV) and `ctP` = cos θp (−1 to 1).

| Component | Mass | cos θp |
|---|---|---|
| Signal (`sigPdf`) | double-sided Crystal Ball (`massBCB`, `sigmaCB`, `alphaL/RCB`, `nL/R`) | `dGoverdctPSigPdf`: (1 − α_γ·α_Λ·cos θp) × ε(cos θp), with α_Λ = 0.754 hard-coded and ε a 4th-order Legendre series (`c1P`…`c4P`), integrated analytically |
| Combinatorial (`combPdf`) | exponential (`CombSlopenCombBkg`) | 4th-order polynomial (`aP1`…`aP4`) |

The full model is `fSig·sigPdf + (1−fSig)·combPdf`, a non-extended RooAddPdf
whose signal yield is `fSig × nData`. Two copies of the model are built: one
reads `Lb2LG_ForGeneration.input` and generates the toy, and one reads
`Lb2LG.input` and fits it. Only `alphaG`, `fSig`, and `CombSlopenCombBkg`
float; the mass shape, acceptance, and background-angle parameters are
constant in both copies.

| Parameter | Generated | Fit start (range) |
|---|---:|---:|
| `alphaG` | 0.5 | 0.1 (−2, 2) |
| `fSig` | 0.35 | 0.3 (0, 1) |
| `CombSlopenCombBkg` [1/MeV] | −8.64×10⁻⁴ | −3×10⁻⁴ (−0.1, 0) |

The fixed parameters are identical in the two files: `massBCB` = 5600 MeV,
`sigmaCB` = 94 MeV, `alphaLCB/RCB` = 2.4/1.5, `nL/R` = 0.48/7.9, `c1P`…`c4P` =
−0.4994, −0.301, 0.027, −0.0694, and `aP1`…`aP4` = −0.820, −0.159, 0.116,
−0.119. The seed is 1900.

With `nToys = 1`, as in the macro, it writes three plots: the m(Λγ)
projection (`Lb2LG_mB.pdf`), the cos θp projection (`Lb2LG_ctP.pdf`), and
cos θp for 5387 < m < 5852 MeV (`Lb2LG_ctP_signalregion.pdf`). Each shows
the total model (blue), signal (red dashed), and combinatorial (black dashed).
With `nToys > 1` it would instead write a `Toys_Results.root` tree of
generated values, fitted values, errors, and pulls.

## Observations while reproducing (not changed)

- `lhcbstyle.C` is called but is not in the repository, so ROOT prints an
  error and the plots use the default ROOT style.
- On the mass plot the "LHCb" label is drawn before the frame and is hidden.
  An empty legend is also added to the frame and shows as a white box at the
  top left.
- In the `nToys > 1` branch, `CombSlopenCombBkg_Fit` and `_Err` store the
  *generated* variable's value and error (lines 435–437 of the macro). The
  pull uses the fitted value and is correct. This matters only for multi-toy
  pull studies.
- `alphaG` is constructed with value −2 outside its [0, 2] range. The input
  file then sets its value to 0.1 and its range to (−2, 2), so this has no
  effect.
- `analyticalIntegral` computes an unused `effctP` that omits the `c3P` term.
  The returned integrals include all terms.
- All mass parameters are in MeV, while the FCC-ee tuples store GeV. The mass
  shape, the acceptance coefficients, and the background angular shape are
  placeholders that the input files fix. They are not yet derived from the
  v5 FCC-ee samples.
