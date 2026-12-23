# B+ -> l nu gamma: central flavour samples and tag comparison (2026-12-13)

## Question

Can the central Winter2023 IDEA Z->cc, Z->ss, Z->ud and Z->tau tau samples be
used directly with the existing B+ reconstruction, and does the proposed
opposite-hemisphere tag improve on the frozen same-hemisphere b-proxy?

## Sample availability

All samples are in the same EDM4hep format and have the same collections used
by `central_loose.py`: `ReconstructedParticles`, `Electron`, `Muon`,
`Photon`, `EFlowTrack`, `MissingET`, `Particle` and `MCRecoAssociations`.

| Sample | Files present | Events/file | Nominal BF | Directly usable |
|---|---:|---:|---:|---|
| Z->bb | 4,398 | 100,000 | 0.15 | Yes; 4,360 files pass the existing metadata audit |
| Z->cc | 5,018 | 100,000 | 0.1203 | Yes; same schema, first file verified |
| Z->ss | 5,015 | 100,000 | 0.156 | Yes; same schema, first file verified |
| Z->ud | 4,995 | 100,000 | 0.272 | Yes; covers uubar+ddbar; first file verified |
| Z->tau tau | 1,000 | 100,000 | 0.03363 | Yes; same schema, first file verified |

The Z->ud sample follows the repository convention
`B(Z->ud) = B(Z->uubar) + B(Z->ddbar) = 0.272`; there is no separate Z->dd or
Z->uu sample in this list. The Z->bb directory contains 4,398 event files, of
which 4,360 are metadata-usable; the existing 22-file exclusion remains.

A full metadata audit of Zcc/Zss/Zud/Ztautau is still required before
production merging. The first file of each sample was opened successfully and
processed by the unchanged `central_loose.py` reader.

## Photon scope

These numbers are **not** a converted-photon analysis. The photon candidate is
a neutral `EFlowPhoton` cluster from `ReconstructedParticles` with type 22 and
lab energy above 0.5 GeV. There is no conversion-vertex reconstruction, no
\(e^+e^-\) pair recovery, and no conversion-specific efficiency or systematic.
The `Photon` collection flag is only the card-level photon subset; it is not a
conversion tag.

The sample is Delphes Winter2023, which does not provide a converter-vertex
collection. A converted photon that survives as a neutral cluster is treated
like any other cluster; its conversion information is not used. The
conversion-aware reconstruction level in WP4 is therefore still open, and the
current signal acceptance and missing-mass resolution must be labelled
**neutral-cluster only**.

The conversion classification present in the truth helpers applies to a
**lepton** whose parent is a photon; it is not a reconstructed converted-photon
path.

## Pilot setup

- `central_loose.py` unchanged selection.
- Signal: 500 forced electron and 500 forced muon events; signal rows are
  truth-filtered to `same_B_direct_photon` only for this acceptance diagnostic.
- Backgrounds: 10,000 events from one file per flavour, no truth filtering.
- Same non-b cuts for all tag definitions: same hemisphere, both reconstructed
  E*(gamma) roots above 1 GeV, visible mass < 5 GeV, corrected mass > 3 GeV,
  loose pi0 veto and lepton isolation.
- The only changed quantity is the b-proxy definition:
  - **same**: `n_disp_hemi >= 1` (frozen `pass_all`);
  - **opposite**: `n_disp_other >= 1`;
  - **either**: either side;
  - **both**: both sides.
- The frozen `pass_all` is unchanged; the new flags are additional columns.

Outputs:
`outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/tag_comparison.json`.

## Signal acceptance

Unique-event counts after the non-b cuts:

| Sample | Base events | same | opposite | either | both |
|---|---:|---:|---:|---:|---:|
| signal e | 101 | 83 | 95 | 99 | 79 |
| signal mu | 94 | 83 | 90 | 93 | 80 |
| combined | 195 | 166 | 185 | 192 | 159 |

The signal acceptance is defined relative to the truth-matched direct signal
candidates. Opposite-side tagging retains about 11% more signal than the
frozen same-side definition; requiring both sides loses about 4% relative to
same.

## Background rates at 10k

The expected Tera-Z column uses `N_Z = 6e12` and the nominal flavour
branching fractions. It is a **loose-selection rate diagnostic**, not a fit
yield and not a tight-band background prediction.

| Sample | Base events | Tag | Tag events | Expected Tera-Z | 95% upper |
|---|---:|---|---:|---:|---:|
| Zbb | 237 | same | 217 | 1.953e10 | 2.227e10 |
| Zbb | 237 | opposite | 204 | 1.836e10 | 2.102e10 |
| Zbb | 237 | both | 184 | 1.656e10 | 1.910e10 |
| Zcc | 70 | same | 49 | 3.537e9 | 4.671e9 |
| Zcc | 70 | opposite | 48 | 3.465e9 | 4.589e9 |
| Zcc | 70 | both | 35 | 2.526e9 | 3.510e9 |
| Zss | 4 | same | 1 | 9.36e7 | 5.30e8 |
| Zss | 4 | opposite | 2 | 1.872e8 | 6.82e8 |
| Zss | 4 | both | 1 | 9.36e7 | 5.30e8 |
| Zud | 8 | same | 4 | 6.528e8 | 1.678e9 |
| Zud | 8 | opposite | 1 | 1.632e8 | 9.24e8 |
| Zud | 8 | both | 1 | 1.632e8 | 9.24e8 |
| Ztautau | 83 | same | 52 | 1.049e9 | 1.375e9 |
| Ztautau | 83 | opposite | 56 | 1.130e9 | 1.466e9 |
| Ztautau | 83 | both | 40 | 8.071e8 | 1.098e9 |

The 95% upper column uses the Wilson interval on the processed-event
denominator. For Zud and Zss the interval is dominated by the small number of
base events and is not a production precision.

### Total loose background

| Tag | Zbb | Non-Zbb | Total | Relative to same |
|---|---:|---:|---:|---:|
| same | 1.953e10 | 5.332e9 | 2.486e10 | 1.000 |
| opposite | 1.836e10 | 4.945e9 | 2.330e10 | 0.937 |
| both | 1.656e10 | 3.590e9 | 2.015e10 | 0.810 |
| either | 2.133e10 | 6.687e9 | 2.802e10 | 1.127 |

Non-Zbb is **27% of the Zbb loose rate** for the frozen same-side tag. It is
not negligible and must be in the fit. The dominant additions are Zcc
(3.5e9) and Ztautau (1.0e9); Zss and Zud are smaller after the b-proxy.

With the same direct-signal normalization, the loose `S/sqrt(B)` ordering is

| Tag | S (combined) | B | S/sqrt(B), relative |
|---|---:|---:|---:|
| same | 166 | 2.486e10 | 1.00 |
| opposite | 185 | 2.330e10 | 1.15 |
| both | 159 | 2.015e10 | 1.06 |
| either | 192 | 2.802e10 | 1.09 |

This is not a fit and not a replacement for the frozen result. It says that the
opposite tag is a viable alternative, not that it is established as better:
the Zbb difference is within the 10k statistical uncertainty, and the Zud/Zss
samples have very few loose base events.

## Verdict on the samples

- **Yes, they are directly usable.** They are the same EDM4hep schema and
  `central_loose.py` processed each first file without conversion.
- **Yes, they are large enough in principle.** Zcc/Zss/Zud have about 500M
  events each; Ztautau has 100M.
- **No, the 10k pilot is not a production background estimate.** It is enough
  to onboard the samples and show the tag ordering; it is not enough for the
  Zud/Zss tails or for a final fit.
- **The full sample audit and merge are still required.** The current Zbb
  production has a known 22-file metadata exclusion; the new samples need the
  same audit before being summed.

## What changed in code

- `central_loose.py` now writes:
  - `pass_b_proxy_same_hemi`
  - `pass_b_proxy_opposite_hemi`
  - `pass_b_proxy_either_hemi`
  - `pass_b_proxy_both_hemi`
  - `pass_all_opposite_hemi_tag`
  - `pass_all_either_hemi_tag`
  - `pass_all_both_hemi_tag`
- `pass_b_proxy` and `pass_all` are unchanged.
- `compare_tag_definitions.py` performs the event-level comparison and writes
  JSON/markdown.
- `config/bplus_lnugamma_central_flavours_20261213.json` records the sample
  paths, file counts, branching fractions and pilot configuration.
- `central_loose._note` no longer crashes when a truth category is empty; this
  was exposed by Ztautau.

## Next step

1. Run the same metadata audit over Zcc/Zss/Zud/Ztautau and record the usable
   file counts.
2. Process a larger independent sample per flavour (or the full central
   samples) and add the measured shapes to the fit, with Zcc/Zss/Zud/Ztautau
   normalization and finite-MC nuisances.
3. Keep the frozen same-side tag as the reference until the full-sample
   fit/BDT comparison is available; then test the opposite and both-side tags
   on the same events.

## Reproduction

```bash
# 10k diagnostic (one file per flavour; exact paths in the config)
python3 studies/bplus_lnugamma/central_loose.py \
  --input /eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_Zcc_ecm91/events_000046867.root \
  --max-events 10000 \
  --out-dir outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zcc \
  --tag zcc

python3 studies/bplus_lnugamma/compare_tag_definitions.py \
  --sample signal_e=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/signal_e \
  --sample signal_mu=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/signal_mu \
  --sample zbb=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zbb \
  --sample zcc=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zcc \
  --sample zss=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zss \
  --sample zud=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/zud \
  --sample ztautau=outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/ztautau \
  --direct signal_e --direct signal_mu \
  --out outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/tag_comparison.json \
  --markdown outputs/studies/bplus_lnugamma/tag_definition_pilot_10k/tag_comparison.md
```

## Checks

- `python3 -m pytest -q studies/bplus_lnugamma/test_central_loose.py` passed.
- `python3 -m py_compile studies/bplus_lnugamma/central_loose.py
  studies/bplus_lnugamma/compare_tag_definitions.py` clean.
- All seven pilot runs returned zero; Ztautau also completed after the empty
  truth-note fix.
- `git diff --check` clean.
