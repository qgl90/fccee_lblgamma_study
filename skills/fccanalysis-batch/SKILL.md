---
name: fccanalysis-batch
description: Use when running an FCCAnalyses (fccanalysis) RDataFrame analysis over EDM4hep samples locally or on lxplus HTCondor - writing the analysis module, choosing chunks, bounded test runs, native --batch submission, or wrapping per-chunk jobs with lxhtc for validation and resubmission.
---

# Running FCCAnalyses locally and on HTCondor

Checked against the local build `external/FCCAnalyses` (pre-edm4hep1 branch,
`scripts/build_fccanalyses.sh`). Always `source external/FCCAnalyses/setup.sh`
in a shell **without** another Key4hep stack, and call
`external/FCCAnalyses/bin/fccanalysis`.

## 1. The analysis module declares everything

An `fccanalysis run` module (e.g. `analysis/studies/analysis_preselection_v5.py`)
is a Python file whose `Analysis` class/attributes declare:

| Attribute | Role |
|---|---|
| `process_list` | `{sample: {"chunks": N, "fraction": f, "output": name}}` |
| `input_dir` / `prod_tag` | where sample files are (or `--files-list` per job) |
| `output_dir` | local output; absolute → `<dir>/<sample>/chunk_<i>.root` |
| `output_dir_eos`, `eos_type` | if set, each job `xrdcp`s to `root://<eos_type>.cern.ch/<dir>/<sample>/chunk_<i>.root` |
| `n_threads` (`nCPUS`) | RDataFrame threads = `RequestCpus` |
| `batch_queue`, `comp_group` | `+JobFlavour`, `+AccountingGroup` (FCC: `group_u_FCC.local_gen`) |
| `user_batch_config` | extra shell lines inserted into each job script |
| `include_paths` | C++ headers JIT-compiled per job (a missing include fails *every* job at start) |
| `analyzers(df)`, `output()` | the RDataFrame graph and saved branches |

The repo's wrappers accept these as CLI options
(`--input-glob --chunks --ncpus --queue --comp-group --output-eos --eos-type
--files-list --nevents --sample-name`); run with `--help` to confirm.

## 2. Two meanings of "batch"

`run_batch = True` in the module means *submit*; the CLI flag
`fccanalysis run MODULE --batch --output X --files-list F…` means *I am one
sub-job: run in-process over these files and write X*. The native job
scripts use the second form, and so do this repo's Condor workers
(`scripts/condor_stage1_v5_worker.sh`).

- **One sub-job / local run:** `--batch --output out.root --files-list <files>`
  runs in-process; `--nevents N` bounds it. Use ≤1,000 events for a
  development trial and a distinct output name.
- **Native submission (module `run_batch = True`, no `--batch` flag):**
  1. splits the sample file list into `chunks` (`numpy.array_split`, empty chunks dropped);
  2. runs `make install` in `build/` (libraries must already build);
  3. writes `BatchOutputs/<date>/<sample>/job_<sample>_chunk_<i>.sh` — each
     sources `setup.sh`, `cd`s into `job_<sample>_chunk_<i>/`, runs
     `fccanalysis run MODULE --batch --output … --files-list <chunk files>`,
     then `cp`/`xrdcp`s `chunk_<i>.root` to the final place;
  4. writes `job_desc_<sample>.cfg` (getenv, `OpSysAndVer` from the build OS,
     `has_avx2`, `max_retries = 1`, `on_exit_remove` on exit 0) and submits it.
- Logs: `external/FCCAnalyses/BatchOutputs/<date>/<sample>/condor_job.*.{out,error,log}`.
  These directories are the only record of a native submission — keep the
  date stamp in the run notes.

Native batch has **no output validation and no resubmit-by-chunk**: a failed
chunk is noticed only by counting `chunk_*.root`, and re-running resubmits all
chunks. A JIT error (e.g. a missing header in `include_paths`) makes every job
fail within seconds — always run one chunk locally first.

## 3. Recommended: per-chunk jobs through lxhtc

For production use the project-independent runner
`tools/lxplus_htcondor/` (skill `lxplus-htcondor`): one lxhtc job per chunk,
whose command runs `fccanalysis run MODULE --batch --output out.root
--files-list <files of this chunk>` in scratch and declares
`stage_out = [["out.root", "<EOS>/<sample>/chunk_<i>.root"]]`. You keep the
module's analysis definition, and gain local/batch parity, output checks,
`status`, and `submit --state failed`. The repo's study driver
(`scripts/fccstudy.py`) builds these tasks.

## 4. Checks after any run

- Each output: `events` tree entries == `eventsSelected`; the `eventsProcessed`
  parameter summed over valid chunks is the **denominator** (never the number of
  submitted jobs). Freeze the list of valid chunks before downstream use.
- One schema across chunks (branch names/types).
- Record: FCCAnalyses revision (`git -C external/FCCAnalyses rev-parse HEAD`
  and local diffs), module path and git hash, config files, input list, event
  limit, output dir, `BatchOutputs` stamp or lxhtc task dir.
