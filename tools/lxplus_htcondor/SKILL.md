---
name: lxplus-htcondor
description: Use when work must be split into many batch jobs on CERN lxplus HTCondor - preparing, test-running, submitting, monitoring, debugging and resubmitting jobs, and knowing where outputs and logs land. Project-independent.
---

# Running batch work on lxplus with lxhtc

Tool: `tools/lxplus_htcondor/lxhtc.py` (stdlib Python). Read its `README.md`
for settings. Never hand-write a `.sub` file for new work; write a task module.

## Steps

1. **Unit of work.** Decide what one job does (one input file/chunk, one seed).
   Each job must write its own outputs with the job id in the name and be safe
   to rerun.
2. **Task module** `<project>/condor/<name>_task.py`:
   ```python
   TASK = {"name": "...", "command": "bash {task_dir}/../../scripts/worker.sh {args}",
           "setup": ["source /cvmfs/.../setup.sh"], "flavour": "workday",
           "accounting_group": "group_u_...", "request_cpus": 4, "request_memory": "6 GB",
           "output_root": "/eos/.../outputs/<campaign>"}
   def jobs(args):
       for i, f in enumerate(inputs):
           yield {"id": f"chunk{i:04d}", "args": [f, "out.root"],
                  "stage_out": [["out.root", f"{OUT}/chunk{i:04d}.root"]],
                  "outputs": [f"{OUT}/chunk{i:04d}.root"]}
   ```
   Put the worker logic in a script that writes to the current (scratch) dir.
3. `lxhtc.py check`; then `prepare` with the task dir on AFS.
4. **Local first:** `lxhtc.py local TASK --ids <one id>` with a bounded input
   (an env var or arg that limits events). Read `status/<id>.json`; record the
   wall time and memory to choose `flavour`/`request_memory`.
5. `submit --dry-run`, inspect `submit.sub`; then `submit`.
6. Monitor with `status` (and `condor_q -batch`). For failures: `logs TASK ID --err`
   and the status `error` field; fix, then `submit --state failed`.
7. Report: task dir, output root, jobs done/failed, total wall time, and any
   job ids abandoned. Do not claim a campaign complete while `status` shows
   failed or missing jobs; freeze a list of valid outputs for downstream use.

## Rules

- Task dirs and logs on AFS; bulk outputs to EOS via `stage_out` (xrdcp).
- Never write final outputs to `/tmp` of the submit host — it is not durable.
- Only resubmit by job id; never delete finished outputs to "start clean"
  without the user's agreement.
- Keep the task module in git; `jobs.jsonl`, logs and status are generated.
