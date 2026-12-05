# Local Delphes PR #226 stack (2026-12-05)

Records how `/localdisk2/rquaglia/fcc_stacks` was built; the builds themselves stay on local disk.

- **Base:** key4hep 2023-04-08 (CentOS 7 build: ROOT 6.26.10, EvtGen 02.02.00, EDM4hep 0.7.2, podio 0.16.2). The EDM4hep output format is the same as production.
- **Delphes:** github delphes/delphes `refs/pull/226/head` = `0f85523`, plus `delphes_pr226_local_patches.diff`.
  - `ROOT/RVersion.hxx` → `RVersion.h`, needed for ROOT 6.26.
  - The Eve7 display is disabled.
- **k4SimDelphes:** v00-03-01 (the production version), rebuilt against that Delphes.
- **Build:** `build_delphes_pr226.sh` inside apptainer `/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/key4hep/k4-deploy/centos7:latest`. The CentOS 7 stack cannot generate ROOT dictionaries on the EL9 host.
- **Run:** natively, with `setup_delphes_pr226.sh` as `GEN_SETUP` (the study YAML `setup:` key).
- **Card syntax on the new Delphes:**
  - Top-level Tcl variables must be referenced as `$::NAME`.
  - Booleans must be lowercase.
  - Convert old cards with `scripts/delphes_card_tclns.py`. The PR's own ALFA card needs this too.
- **Stage 1 at B ≠ 2 T:** needs the field-aware FCCAnalyses copy. See `docs/FIELD_B3T_REVIEW_2026-12-05.md`.
