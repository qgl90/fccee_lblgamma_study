# Review note: `event_entry` is not the input entry in multithreaded Stage 1 jobs (2026-12-06)

**Question.** Offline studies read MC truth back from the central EDM4hep event of a selected
Stage 1 candidate (`survivor_ancestry.py`, `gg_design_breakdown.py`). Is `event_entry` the
right entry of the input file?

**Finding.** No, not for Condor outputs. Stage 1 defines `event_entry = rdfentry_`, and the jobs
run with `--ncpus 4` (`scripts/stage1_v5_job.sh`). With implicit multithreading, `rdfentry_` is
not the input tree entry. Check on `zbb_v5_mva_gg` chunk 0 (2,401 Stage 1 rows, input of
100,000 events): the reco photon energy at `gg_photon1_index` matches the input event for only
the first 87 rows (entries < 7,456). After that the true entries are offset by cluster-dependent
amounts (7,456 → 22,348; 20,848 → 28,294; 99,984 → 74,444). `event_entry` stays monotonic, so
the offset is not visible from the tuple alone. Single-threaded local runs are unaffected.

**Fix.** `studies/mva/entry_map.py` finds the input entry from a fingerprint: number of reco
particles (`len(reco_mc_index)`), the photon daughter index, and its float32 energy. The match is
then validated against the Stage 1 truth link (`reco_mc_index[photon]` vs `MCRecoAssociations`).
On the first file all 305 selected events map uniquely and pass validation. The counts
(`unique` / `ambiguous` / `none` / `truth_mismatch`) are stored in each output.

**What was affected (results produced 2026-12-05/06, before the fix):**

| Result | Affected? |
|---|---|
| γγ per-design π0 topology (`docs/data/gg_design_breakdown_cut0p4_20261206.json`) | **Yes, superseded.** Its "30% not a photon in MC" class and the 123 closure mismatches came from reading the wrong events. The rerun with the fix is in `docs/data/gg_pi0_followups_20261206.json`. |
| Survivor ancestry, non-signal classes (γγ, K*γ "same b / two b / b+non-b / no b", photon origin) | **Yes**, rerun with the fix. |
| Survivor counts, the "signal" class (541 genuine K*0γ, 2 γγ), μμγ = 0 after the vetoes | No: these come from the selection and the in-job truth flag. |
| In-job truth (`*_truth_matched`, `reco_mc_*`, `gg_photon*_parent_pdg`), BDT training and the split | No: the split hash uses `event_entry` only as a row label. |

Older scripts checked:
- They either read the in-job truth (`classify_post_bdt_zbb_truth.py`), or already match by photon
  index and energy (`study_diphoton_veto.py --match-by-photon`, `plot_v3_candidate_event_3d.py`).
- `study_cos_theta_p.py` aborts on an angle mismatch.
- No published v3/v5 number is affected.

**Limitations.**
- `rdfentry_` under multithreading is not guaranteed reproducible between reruns. A file that
  is reprocessed can change `event_entry`, and with it the hash-based train/validation/test split
  of its rows.

**Proposed next step (PI decision).**
- Add an explicit input-entry column to Stage 1, e.g. from the EDM4hep `EventHeader` or a
  single-threaded entry counter, in the next production. That makes the readback exact and the
  split reproducible.
- Until then, every new readback must go through `entry_map`.
- The running campaigns are not touched.

## Decision and implementation (PI, 2026-12-06): input-entry column for the next production

**Decision.** The PI approved an exact input-entry column in Stage 1 for the next production.

**Implementation** (`analysis/studies/input_entry.py`, hooked once in the shared dispatcher
`analysis/studies/analysis_preselection_zbb.py`, so it covers all modes):
- **Switch.** Active only with `STAGE1_INPUT_ENTRY=1`; the study YAML key is
  `stage1.input_entry: true`, passed by `scripts/fccstudy.py`. When off, the output is unchanged,
  so the campaigns already running or queued are unaffected.
- **Columns.** `input_entry` is the entry in the input file; `input_file_hash` is a hash of the
  input file and tree name, for multi-file jobs.
- **Method.** At each RDataFrame task start, `DefinePerSample` reads `RSampleInfo::EntryRange().first`.
  A per-slot counter starts there and is incremented by a pass-through Filter placed before every
  other node. Requires ROOT ≥ 6.28 (the FCCAnalyses stack has 6.28/10).
- **Propagation.** Both soft-cut filters (`stage1_bdt_filter.py`, `stage2_v5_filter.py`)
  snapshot all columns, so the new columns are kept.

**Validation.**

| Test | Rows | `input_entry` correct | `rdfentry_` correct |
|---|---|---|---|
| Standalone RDF, 4 threads, full central Z→bb file (100k events, downstream filter) | 51,841 | 51,841 (set equal to the expected entries, unique) | 1,876 |
| Same, 1 thread | 51,841 | 51,841 | 51,841 |
| Real job script (γγ module, 1,000 events; FCCAnalyses runs single-threaded with `--nevents`) | 27 | 27 | 27 (single-threaded) |
| Real job script, γγ module, full file (100k events), 4 threads (PI-approved check) | 2,401 | 2,401 (unique) | 87 (same as the production file) |

The photon-energy fingerprint at `gg_photon1_index` was used for the real-job test.

The real multithreaded job is validated (last row). As a routine check, compare `input_entry`
against `entry_map` on the first finished file of each new production.
