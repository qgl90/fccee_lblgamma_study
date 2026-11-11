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

## Run in scratch, transfer at the end

Every job runs in its own scratch directory (`$_CONDOR_SCRATCH_DIR` on batch,
`$TMPDIR` locally) and writes plain local files there. Only when the command
exits 0 does lxhtc transfer the declared files to their final place, verify
them, record each transfer in `status/<id>.json`, and clean the scratch dir
(kept on failure for debugging; set `LXHTC_KEEP_SCRATCH=1` to always keep it).
This is the `fccanalysis` batch pattern, made configurable:

| fccanalysis | lxhtc |
|---|---|
| `outputDir` (job-local `chunk_<i>.root`) | job writes `produces` files in its scratch dir |
| `outputDirEos` | task `output_dir` (local/AFS path, `/eos/...`, or `root://...`) |
| `eosType` | task `eos_type` (`eoslhcb`, `eosuser`, `eospublic`, …; default guessed from the path) |
| `<process>/chunk_<i>.root` | job `dest_subdir` + produced name (globs allowed), or explicit `stage_out` pairs to rename |
| `xrdcp` once, unchecked | `xrdcp --path` with `stage_retries` attempts, then size (or `verify: adler32`) check |

```python
TASK = {"name": "ntuples", "command": "python3 /afs/.../make_ntuple.py {args} -o ntuple.root",
        "output_dir": "/eos/user/r/rquaglia/ntuples/v1", "eos_type": "eosuser"}
def jobs(args):
    for i, f in enumerate(files):
        yield {"id": f"chunk{i}", "args": [f], "dest_subdir": "zbb", "produces": ["ntuple.root", "*.json"]}
```
Change the destination without touching the module:
`lxhtc.py prepare ntuples_task.py --output-dir /eos/lhcb/.../ntuples/v2 --eos-type eoslhcb`.
Jobs also see it as `$LXHTC_OUTPUT_DIR` and the `{output_dir}` placeholder.
Without `xrdcp` (some local hosts) an `/eos/...` destination is written through
the FUSE mount; local/AFS destinations are written to `<name>.part` and renamed,
so a partial file never appears under its final name. `output_dir` on `/tmp`
is refused for real submissions.

## Concepts

| Term | Meaning |
|---|---|
| task module | your `*_task.py`: `TASK = {...}` settings + `def jobs(args): yield {...}` |
| task dir | on **AFS**: `task.json`, `jobs.jsonl`, `submit.sub`, `logs/`, `status/`, `submissions.jsonl` |
| job | one command: `id`, `args`, `env`, `vars`, `produces` (+`dest_subdir`), `stage_out` ([file in scratch, final dest]), `outputs` (extra files that must exist) |
| wrapper | `lxhtc.py _exec TASK ID` — identical under Condor and `local`; writes `status/<id>.json` |

A job is **done** only if its command exits 0, every produced/`stage_out`
file is transferred and verified, and every declared output exists and is
non-empty. Everything else is **failed** with the reason in its status file.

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
| `output_dir` | none | destination root for `produces` files (see above); printed by `status` |
| `eos_type` | guessed | EOS instance for `/eos/...` destinations |
| `stage_retries` | 3 | transfer attempts per file (10 s, 20 s, … back-off) |
| `verify` | `size` | `size`, `adler32` (xrdcp end-to-end checksum + size) or `none` |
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
