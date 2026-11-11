# lxplus_htcondor — reusable batch runner for CERN lxplus

A single-file (`lxhtc.py`, Python ≥ 3.6, standard library only) task manager
for HTCondor on lxplus. Copy this directory into any project. It is modelled on
the way `fccanalysis` handles batch: an analysis **declares** what it needs and
the runner prepares, submits, stages and tracks the jobs.

```
tools/lxplus_htcondor/
  lxhtc.py              CLI + importable Task class
  examples/hello_task.py  minimal declarative task module
  tests/test_lxhtc.sh   self-test (no Condor needed)
  SKILL.md              agent instructions
```

## Concepts

| Term | Meaning |
|---|---|
| task module | your `*_task.py`: `TASK = {...}` settings + `def jobs(args): yield {...}` |
| task dir | on **AFS**: `task.json`, `jobs.jsonl`, `submit.sub`, `logs/`, `status/`, `submissions.jsonl` |
| job | one command: `id`, `args`, `env`, `vars`, `outputs` (must exist, non-empty), `stage_out` ([file in scratch, final dest]) |
| wrapper | `lxhtc.py _exec TASK ID` — identical under Condor and `local`; writes `status/<id>.json` |

A job is **done** only if its command exits 0, every `stage_out` copy succeeds
(`xrdcp` for `/eos/...`, `cp` otherwise) and every declared output exists and
is non-empty. Everything else is **failed** with the reason in its status file.

## Workflow

```bash
L=tools/lxplus_htcondor/lxhtc.py
python3 $L check                                   # condor, kerberos, xrdcp, AFS cwd, haggis rights
python3 $L prepare my_task.py --task-dir /afs/.../condor_tasks/my_task -a <arg> ...
python3 $L local  /afs/.../my_task --ids <one id>  # same wrapper, run here first
python3 $L submit /afs/.../my_task --dry-run       # inspect submit.sub and queue
python3 $L submit /afs/.../my_task                 # submits jobs not done and not queued
python3 $L status /afs/.../my_task [-v]            # counts by state + failed ids + output root
python3 $L logs   /afs/.../my_task <id> [--err]    # tail stdout/stderr + status record
python3 $L submit /afs/.../my_task --state failed  # resubmit only failures
python3 $L outputs /afs/.../my_task                # expected outputs and whether they exist
```

Re-running `prepare` regenerates `jobs.jsonl` but keeps `status/`, so finished
jobs are not rerun (resubmission is idempotent by job id).

## Task settings (`TASK` dict)

| Key | Default | Notes |
|---|---|---|
| `command` | — | template; `{args}` `{id}` `{task_dir}` `{scratch}` and per-job `vars` |
| `setup` | `[]` | shell lines before the command, e.g. `source /cvmfs/.../setup.sh` |
| `env` | `{}` | task-wide environment; jobs add their own |
| `flavour` | `longlunch` | espresso 20m, microcentury 1h, longlunch 2h, workday 8h, tomorrow 1d, testmatch 3d, nextweek 1w |
| `accounting_group` | none | e.g. `group_u_FCC.local_gen`; list yours with `haggis rights` |
| `request_cpus/memory/disk` | 1 / 2 GB / 2 GB | match `--ncpus` of multithreaded tools |
| `max_retries` | 1 | Condor-level retry on non-zero exit |
| `getenv` | False | prefer explicit `setup`/`env`; True copies the submit shell (fragile) |
| `want_os` | none | `MY.WantOS` (e.g. `el9`) |
| `send_credential` | True | forwards Kerberos so jobs can read AFS/EOS |
| `workdir` | `scratch` | job runs in a private scratch dir (`$_CONDOR_SCRATCH_DIR`), removed on success |
| `output_root` | none | informational: where final outputs land (printed by `status`) |
| `extra_submit` | `[]` | raw submit lines |

## lxplus rules this encodes

- Submit from, and keep task dirs/logs on, **AFS** (or another shared FS
  visible to the schedd). Never put Condor `log/output/error` on EOS.
- Write bulk outputs to **EOS from the job with `xrdcp`** (`stage_out`), not by
  writing through the FUSE mount; produce in scratch first, copy at the end, so
  a killed job never leaves a half-written final file.
- One job = one independent unit (one input chunk). A failed job is retried by
  id without touching finished ones; outputs carry the job id in their name.
- Choose `JobFlavour` from a measured local run of one job (+ margin); jobs
  are killed at the flavour limit.
- Long Condor clusters (>~5k jobs): add `max_materialize = 2000` via `extra_submit`.
- Kerberos: run `kinit` before submitting; long campaigns need a renewed ticket.
- ROOT-based jobs reading EOS: prefer `root://` URLs or `xrdcp` input to scratch
  (FUSE reads have segfaulted some ROOT versions).
- Do not source an experiment stack in the submit shell; source it in `setup`.
