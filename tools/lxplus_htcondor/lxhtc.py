#!/usr/bin/env python3
"""lxhtc: a small, self-contained HTCondor task manager for CERN lxplus.

A *task* is a directory (on AFS) that holds one JSON spec, one job list and
everything Condor writes back.  Each job is one command with its own
arguments, environment and expected outputs.  The same per-job wrapper runs
under Condor and locally, so a local smoke test exercises the exact code
path of a batch job.

    TASK/
      task.json          task-wide settings (command template, resources, outputs root)
      jobs.jsonl         one JSON object per job: id, args, env, outputs
      submit.sub         generated HTCondor submit description
      queue_<n>.txt      job ids submitted in submission n
      submissions.jsonl  history: time, cluster id, job ids
      logs/<id>.out|err  stdout / stderr of each job (Condor or local)
      logs/condor.log    HTCondor user log of all clusters
      status/<id>.json   written by the wrapper: state, host, times, exit code, outputs

Standard library only (Python >= 3.6) so it runs with the lxplus system
python and inside any experiment stack.  Import it (`Task`) to build tasks
from a project driver, or use the CLI:

    lxhtc.py submit  TASK [--dry-run] [--state missing|failed|all] [--ids ...]
    lxhtc.py status  TASK [--json]
    lxhtc.py logs    TASK JOBID [--err] [--tail N]
    lxhtc.py local   TASK [-j N] [--state ...] [--ids ...]
    lxhtc.py outputs TASK              # list expected outputs and whether they exist
    lxhtc.py check                     # lxplus environment sanity checks
    lxhtc.py init    TASK --command '...' [--flavour ...]   # minimal spec by hand
"""
import argparse
import concurrent.futures
import datetime as _dt
import json
import os
import shlex
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()

# CERN batch JobFlavour -> maximum wall time
FLAVOURS = {"espresso": "20m", "microcentury": "1h", "longlunch": "2h", "workday": "8h",
            "tomorrow": "1d", "testmatch": "3d", "nextweek": "1w"}

DEFAULTS = {
    "name": None,
    # Command template. Placeholders: {args} (shell-quoted job args), {id}, {task_dir}, {output_dir},
    # {scratch}, and any key of the job's "vars" dict.
    "command": None,
    "workdir": "scratch",        # "scratch" (job-private temp dir) or an absolute path
    "flavour": "longlunch",
    "accounting_group": None,    # e.g. group_u_FCC.local_gen ; see `haggis rights`
    "request_cpus": 1,
    "request_memory": "2 GB",
    "request_disk": "2 GB",
    "max_retries": 1,
    "getenv": False,             # True copies the submit shell env (fragile; prefer env/setup)
    "env": {},                   # task-wide environment for every job
    "setup": [],                 # shell lines run before the command (e.g. "source .../setup.sh")
    "want_os": None,             # e.g. "el9" (CERN MY.WantOS); None = schedd default
    "send_credential": True,     # MY.SendCredential: forward Kerberos for AFS/EOS
    "python": "/usr/bin/python3",
    "extra_submit": [],          # raw lines appended to the submit description
    "output_root": None,         # informational only (kept for older task specs)
    # ---- run in scratch, transfer at the end (fccanalysis outputDir/outputDirEos/eosType) ----
    "output_dir": None,          # final destination root: local/AFS path, /eos/... path or root:// URL
    "eos_type": None,            # EOS instance, e.g. eoslhcb, eosuser, eospublic -> root://<eos_type>.cern.ch
    "stage_retries": 3,          # attempts per file transfer
    "verify": "size",            # after transfer: size | adler32 (xrdcp end-to-end checksum) | none
}


def _now():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def _read_jsonl(path):
    if not path.exists():
        return []
    with open(path) as fh:
        return [json.loads(line) for line in fh if line.strip()]


def _is_eos(path):
    return str(path).startswith("/eos/") or str(path).startswith("root://")


def _xrootd_url(path, endpoint=None):
    p = str(path)
    if p.startswith("root://"):
        return p
    endpoint = endpoint or os.environ.get("LXHTC_EOS_MGM")
    if endpoint is None:
        # /eos/<instance>/... -> root://eos<instance>.cern.ch ; experiment -> eospublic ; user/home-* -> eosuser
        parts = p.split("/")
        inst = parts[2] if len(parts) > 2 else "user"
        if inst == "experiment":
            endpoint = "root://eospublic.cern.ch"
        elif inst == "user" or inst.startswith("home-"):
            endpoint = "root://eosuser.cern.ch"
        else:
            endpoint = "root://eos%s.cern.ch" % inst
    return "%s//%s" % (endpoint.rstrip("/"), p.lstrip("/"))


class Task:
    """Build, submit and inspect one task directory."""
    jobs_file = "jobs.jsonl"

    def __init__(self, task_dir):
        self.dir = Path(task_dir).resolve()

    # ---------- creation ----------
    @classmethod
    def create(cls, task_dir, overwrite_jobs=False, **settings):
        t = cls(task_dir)
        t.dir.mkdir(parents=True, exist_ok=True)
        (t.dir / "logs").mkdir(exist_ok=True)
        (t.dir / "status").mkdir(exist_ok=True)
        spec = dict(DEFAULTS)
        if (t.dir / "task.json").exists():
            spec.update(json.loads((t.dir / "task.json").read_text()))
        unknown = set(settings) - set(DEFAULTS)
        if unknown:
            raise ValueError("unknown task settings: %s" % sorted(unknown))
        spec.update(settings)
        spec["name"] = spec["name"] or t.dir.name
        if not spec["command"]:
            raise ValueError("task needs a command template")
        if spec["flavour"] not in FLAVOURS:
            raise ValueError("flavour must be one of %s" % list(FLAVOURS))
        spec.setdefault("created", _now())
        (t.dir / "task.json").write_text(json.dumps(spec, indent=2) + "\n")
        if overwrite_jobs and (t.dir / "jobs.jsonl").exists():
            (t.dir / "jobs.jsonl").unlink()
        return t

    def replace_jobs(self, jobs, keep):
        """New job list: `jobs`, plus the current records of the other ids in `keep` (e.g. jobs still in the queue).

        Written to a new file and renamed, so a job starting meanwhile always finds its record."""
        new = {str(j["id"]) for j in jobs}
        kept = [j for j in self.jobs() if j["id"] in keep and j["id"] not in new]
        path = self.dir / "jobs.jsonl"
        tmp = Task(self.dir)
        tmp.jobs_file = "jobs.jsonl.new"
        if (self.dir / tmp.jobs_file).exists():   # left by an interrupted call
            (self.dir / tmp.jobs_file).unlink()
        tmp.add_jobs(kept + list(jobs))
        (self.dir / tmp.jobs_file).replace(path)

    def add_jobs(self, jobs):
        """Append jobs: dicts with id, and optional args (list), env, vars, outputs, stage_out."""
        existing = {j["id"] for j in self.jobs()}
        with open(self.dir / self.jobs_file, "a") as fh:
            for j in jobs:
                jid = str(j["id"])
                if not jid.replace("_", "").replace("-", "").replace(".", "").isalnum():
                    raise ValueError("job id must be [A-Za-z0-9_.-]: %r" % jid)
                if jid in existing:
                    raise ValueError("duplicate job id %s" % jid)
                existing.add(jid)
                rec = {"id": jid, "args": [str(a) for a in j.get("args", [])],
                       "env": {k: str(v) for k, v in j.get("env", {}).items()},
                       "vars": {k: str(v) for k, v in j.get("vars", {}).items()},
                       # outputs: files that must exist and be non-empty when the job ends.
                       "outputs": [str(o) for o in j.get("outputs", [])],
                       # stage_out: [[local_name_in_workdir, final_destination], ...]
                       "stage_out": [[str(a), str(b)] for a, b in j.get("stage_out", [])],
                       # produces: files (or glob patterns) the job writes in its scratch dir; each is
                       # transferred to <output_dir>/<dest_subdir>/<name> when the command succeeds.
                       "produces": [str(x) for x in j.get("produces", [])],
                       "dest_subdir": str(j.get("dest_subdir", "")),
                       "meta": j.get("meta", {})}
                fh.write(json.dumps(rec) + "\n")

    # ---------- accessors ----------
    @property
    def spec(self):
        return json.loads((self.dir / "task.json").read_text())

    def jobs(self):
        return _read_jsonl(self.dir / self.jobs_file)

    def job(self, jid):
        for j in self.jobs():
            if j["id"] == str(jid):
                return j
        raise KeyError("no job %s in %s" % (jid, self.dir))

    def status(self, jid):
        p = self.dir / "status" / ("%s.json" % jid)
        return json.loads(p.read_text()) if p.exists() else None

    def _condor_active(self):
        """job id -> condor state for jobs still in the queue. A failed query is an error, not an empty queue."""
        subs = _read_jsonl(self.dir / "submissions.jsonl")
        clusters = [str(s["cluster"]) for s in subs if s.get("cluster")]
        if not clusters or shutil.which("condor_q") is None:
            return {}
        codes = {"1": "idle", "2": "running", "5": "held", "7": "suspended", "3": "removing"}
        out = subprocess.run(["condor_q", *clusters, "-af", "LXHTC_JOBID", "JobStatus", "HoldReason"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if out.returncode != 0:
            raise SystemExit("condor_q failed, so the state of submitted jobs is unknown; nothing done:\n" + out.stderr)
        active = {}
        for line in out.stdout.splitlines():
            parts = line.split(None, 2)
            if len(parts) >= 2:
                active[parts[0].strip('"')] = codes.get(parts[1], parts[1])
        return active

    def states(self):
        """job id -> one of done, failed, running, idle, held, submitted, new."""
        active = self._condor_active()
        submitted = set()
        for s in _read_jsonl(self.dir / "submissions.jsonl"):
            submitted.update(s.get("ids", []))
        res = {}
        for j in self.jobs():
            st = self.status(j["id"])
            if j["id"] in active:
                res[j["id"]] = active[j["id"]]
            elif st and st["state"] in ("done", "failed"):
                res[j["id"]] = st["state"]
            elif st and st["state"] == "running":
                # wrapper started but no longer in queue and never finished: killed / evicted
                res[j["id"]] = "running" if not submitted or shutil.which("condor_q") is None else "failed"
            elif j["id"] in submitted:
                res[j["id"]] = "submitted"
            else:
                res[j["id"]] = "new"
        return res

    def select(self, state="missing", ids=None, among=None):
        """Jobs by explicit ids, or by state. `among` restricts the choice to these job ids."""
        among = None if among is None else set(map(str, among))
        if ids:
            wanted = set(map(str, ids))
            return [j for j in self.jobs() if j["id"] in wanted]
        states = self.states()
        if state == "all":
            keep = set(states)
        elif state == "failed":
            keep = {k for k, v in states.items() if v == "failed"}
        elif state == "missing":
            # not done and not known to be queued. "submitted" (no status file yet and not
            # visible in condor_q) counts as missing only when condor_q is available to say so.
            can_query = shutil.which("condor_q") is not None
            keep = {k for k, v in states.items()
                    if v in ("new", "failed") or (v == "submitted" and can_query)}
        else:
            raise ValueError(state)
        return [j for j in self.jobs() if j["id"] in keep and (among is None or j["id"] in among)]

    # ---------- submission ----------
    def write_submit(self, ids, n):
        s = self.spec
        queue = self.dir / ("queue_%d.txt" % n)
        queue.write_text("".join("%s\n" % i for i in ids))
        lines = [
            "# generated by lxhtc %s" % _now(),
            "universe       = vanilla",
            "executable     = %s" % s["python"],
            "arguments      = %s _exec %s $(jobid)" % (HERE, self.dir),
            "initialdir     = %s" % self.dir,
            "output         = %s/logs/$(jobid).out" % self.dir,
            "error          = %s/logs/$(jobid).err" % self.dir,
            "log            = %s/logs/condor.log" % self.dir,
            "should_transfer_files = NO",
            "getenv         = %s" % ("True" if s["getenv"] else "False"),
            "request_cpus   = %s" % s["request_cpus"],
            "request_memory = %s" % s["request_memory"],
            "request_disk   = %s" % s["request_disk"],
            '+JobFlavour    = "%s"' % s["flavour"],
            "max_retries    = %s" % s["max_retries"],
            '+LXHTC_JOBID   = "$(jobid)"',
            '+LXHTC_TASK    = "%s"' % s["name"],
            "batch_name     = %s" % s["name"],
        ]
        if s["accounting_group"]:
            lines.append('+AccountingGroup = "%s"' % s["accounting_group"])
        if s["send_credential"]:
            lines.append("MY.SendCredential = True")
        if s["want_os"]:
            lines.append('MY.WantOS = "%s"' % s["want_os"])
        lines += list(s["extra_submit"])
        lines.append("queue jobid from %s" % queue)
        sub = self.dir / "submit.sub"
        sub.write_text("\n".join(lines) + "\n")
        return sub

    def submit(self, state="missing", ids=None, dry_run=False, among=None):
        jobs = self.select(state, ids, among)
        if not jobs:
            print("nothing to submit (%s)" % state)
            return None
        problems = self.preflight(jobs)
        if problems and not dry_run:
            raise SystemExit("preflight failed:\n  " + "\n  ".join(problems))
        for msg in problems:
            print("WARNING (fatal for a real submit): " + msg)
        n = len(_read_jsonl(self.dir / "submissions.jsonl"))
        sub = self.write_submit([j["id"] for j in jobs], n)
        print("%d jobs -> %s" % (len(jobs), sub))
        if dry_run:
            print(sub.read_text())
            return None
        if shutil.which("condor_submit") is None:
            raise SystemExit("condor_submit not found: run on lxplus (or use `local`)")
        moved = []
        for j in jobs:   # a resubmitted job starts from a clean status
            p = self.dir / "status" / ("%s.json" % j["id"])
            if p.exists():
                p.rename(p.with_suffix(".json.prev"))
                moved.append(p)
        out = subprocess.run(["condor_submit", "-terse", str(sub)], stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, universal_newlines=True)
        if out.returncode != 0:
            for p in moved:   # nothing was submitted: put the records back
                if not p.exists():
                    p.with_suffix(".json.prev").rename(p)
            raise SystemExit("condor_submit failed:\n" + out.stderr)
        cluster = out.stdout.strip().split(".")[0]
        with open(self.dir / "submissions.jsonl", "a") as fh:
            fh.write(json.dumps({"time": _now(), "cluster": cluster, "n": n,
                                 "ids": [j["id"] for j in jobs]}) + "\n")
        print("submitted cluster %s" % cluster)
        return cluster

    def preflight(self, jobs):
        problems = []
        if str(self.dir).startswith("/eos/"):
            problems.append("task dir is on EOS; Condor logs and the status dir must live on AFS")
        elif not str(self.dir).startswith("/afs/"):
            problems.append("task dir %s is not on AFS: batch nodes cannot write its logs/status" % self.dir)
        if not str(HERE).startswith("/afs/") and not str(HERE).startswith("/cvmfs/"):
            problems.append("lxhtc.py itself (%s) is not on a filesystem visible to batch nodes" % HERE)
        s = self.spec
        if s["flavour"] not in FLAVOURS:
            problems.append("bad flavour %s" % s["flavour"])
        if any(j.get("produces") for j in jobs) and not s.get("output_dir"):
            problems.append("jobs declare produces but the task has no output_dir")
        if s.get("output_dir", "") and str(s["output_dir"]).startswith("/tmp"):
            problems.append("output_dir %s is node-local /tmp: outputs would be lost" % s["output_dir"])
        for j in jobs:
            try:
                self.render(j, scratch="/tmp/x")
            except KeyError as exc:
                problems.append("job %s: command placeholder %s has no value" % (j["id"], exc))
        return problems

    # ---------- execution (same path for Condor and local) ----------
    def render(self, job, scratch):
        s = self.spec
        values = {"args": " ".join(shlex.quote(a) for a in job["args"]), "id": job["id"],
                  "task_dir": str(self.dir), "scratch": scratch, "output_dir": s.get("output_dir") or ""}
        values.update(job.get("vars", {}))
        return s["command"].format(**values)

    def execute(self, jid, local=False):
        """Run one job; write status/<id>.json. Returns the exit code."""
        job = self.job(jid)
        s = self.spec
        status_path = self.dir / "status" / ("%s.json" % jid)
        if s["workdir"] == "scratch":
            base = os.environ.get("_CONDOR_SCRATCH_DIR") or os.environ.get("TMPDIR") or "/tmp"
            work = Path(base) / ("lxhtc_%s_%s_%d" % (s["name"], jid, os.getpid()))
            work.mkdir(parents=True, exist_ok=True)
        else:
            work = Path(s["workdir"])
            work.mkdir(parents=True, exist_ok=True)
        rec = {"id": jid, "task": s["name"], "state": "running", "host": socket.gethostname(),
               "local": local, "start": _now(), "workdir": str(work),
               "condor": {k: os.environ.get(k) for k in ("_CONDOR_JOB_AD", "_CONDOR_SCRATCH_DIR")
                          if os.environ.get(k)}}
        status_path.write_text(json.dumps(rec, indent=2) + "\n")
        command = self.render(job, scratch=str(work))
        script = "\n".join(["set -eo pipefail"] + list(s["setup"]) + ["set -u", command])
        env = dict(os.environ)
        env.update(s.get("env", {}))
        env.update(job.get("env", {}))
        env["LXHTC_JOBID"], env["LXHTC_TASK_DIR"], env["LXHTC_WORKDIR"] = jid, str(self.dir), str(work)
        env["LXHTC_OUTPUT_DIR"] = s.get("output_dir") or ""
        t0 = time.time()
        print("[lxhtc] %s job %s on %s in %s" % (_now(), jid, rec["host"], work), flush=True)
        print("[lxhtc] command: %s" % command, flush=True)
        code = subprocess.call(["/bin/bash", "-c", script], cwd=str(work), env=env)
        rec["command"] = command
        rec["exit_code"] = code
        # stage out: transfer what the job produced from scratch to its final place
        staged, transfers = [], []
        if code == 0:
            try:
                for src, dest in self.transfer_plan(job, work):
                    t = transfer(src, dest, s)
                    transfers.append(t)
                    staged.append(dest)
            except StageError as exc:
                code = 4
                rec["error"] = str(exc)
        rec["staged"], rec["transfers"] = staged, transfers
        # verify outputs
        missing = []
        if code == 0:
            for out in job.get("outputs", []) + staged:
                if not _exists_nonempty(out, s.get("eos_type")):
                    missing.append(out)
            if missing:
                code = 5
                rec["error"] = "missing or empty outputs: %s" % missing
        rec.update(state="done" if code == 0 else "failed", end=_now(),
                   seconds=round(time.time() - t0, 1), final_code=code, missing_outputs=missing)
        status_path.write_text(json.dumps(rec, indent=2) + "\n")
        if s["workdir"] == "scratch" and code == 0 and not os.environ.get("LXHTC_KEEP_SCRATCH"):
            shutil.rmtree(str(work), ignore_errors=True)
        print("[lxhtc] %s job %s %s (code %s, %.0fs)" % (_now(), jid, rec["state"], code, rec["seconds"]),
              flush=True)
        return code

    def destination(self, job, name):
        """Final location of a produced file: <output_dir>/<dest_subdir>/<name>."""
        root = self.spec.get("output_dir")
        if not root:
            raise StageError("job %s declares produces but the task has no output_dir" % job["id"])
        parts = [root.rstrip("/")] + [x for x in (job.get("dest_subdir", ""), name) if x]
        return "/".join(parts)

    def transfer_plan(self, job, work):
        """[(source in scratch, destination)] for one finished job."""
        import glob as _glob
        plan = []
        for local_name, dest in job.get("stage_out", []):
            plan.append((work / local_name, dest))
        for pattern in job.get("produces", []):
            pattern = pattern.format(id=job["id"])
            if any(c in pattern for c in "*?["):
                matches = sorted(_glob.glob(str(work / pattern)))
                if not matches:
                    raise StageError("no file matches produces pattern %r in %s" % (pattern, work))
                for m in matches:
                    rel = os.path.relpath(m, str(work))
                    plan.append((Path(m), self.destination(job, rel)))
            else:
                plan.append((work / pattern, self.destination(job, pattern)))
        for src, _ in plan:
            if not Path(src).is_file():
                raise StageError("expected output not produced: %s" % src)
        return plan

    def run_local(self, state="missing", ids=None, jobs=1, among=None):
        sel = self.select(state, ids, among)
        print("running %d jobs locally with %d workers" % (len(sel), jobs))

        def one(j):
            with open(self.dir / "logs" / ("%s.out" % j["id"]), "w") as o, \
                    open(self.dir / "logs" / ("%s.err" % j["id"]), "w") as e:
                return j["id"], subprocess.call([sys.executable, str(HERE), "_exec", str(self.dir), j["id"],
                                                 "--local"], stdout=o, stderr=e)
        failed = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
            for jid, code in pool.map(one, sel):
                print("  %s: %s" % (jid, "done" if code == 0 else "FAILED (%s)" % code))
                if code:
                    failed.append(jid)
        return failed

    # ---------- reporting ----------
    def summary(self):
        states = self.states()
        counts = {}
        for v in states.values():
            counts[v] = counts.get(v, 0) + 1
        return {"task": self.spec["name"], "dir": str(self.dir), "jobs": len(states), "counts": counts,
                "failed": sorted(k for k, v in states.items() if v == "failed"),
                "output_root": self.spec.get("output_dir") or self.spec.get("output_root")}


class StageError(RuntimeError):
    pass


def _endpoint_url(dest, eos_type=None):
    """XRootD URL of an EOS destination; plain paths elsewhere are returned unchanged."""
    d = str(dest)
    if d.startswith("root://") or not d.startswith("/eos/"):
        return d
    return _xrootd_url(d, "root://%s.cern.ch" % eos_type if eos_type else None)


def _remote_size(url):
    """Size in bytes of a root:// file, or None if it does not exist / cannot be checked."""
    if shutil.which("xrdfs") is None:
        return None
    host, _, rest = url[len("root://"):].partition("/")
    out = subprocess.run(["xrdfs", host, "stat", "/" + rest.lstrip("/")], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, universal_newlines=True)
    if out.returncode != 0:
        return None
    for line in out.stdout.splitlines():
        if line.strip().startswith("Size:"):
            return int(line.split()[1])
    return None


def _exists_nonempty(path, eos_type=None):
    p = str(path)
    if p.startswith("/eos/") and shutil.which("xrdfs") and not os.path.exists(p):
        p = _endpoint_url(p, eos_type)   # no FUSE mount here: ask the EOS server
    if p.startswith("root://"):
        if shutil.which("xrdfs") is None:
            return True   # cannot check; trust the transfer's own verification
        size = _remote_size(p)
        return bool(size)
    return os.path.isfile(p) and os.path.getsize(p) > 0


def transfer(src, dest, spec):
    """Copy one produced file to its destination with retries and verification.

    EOS destinations (/eos/... or root://) go through xrdcp to
    root://<eos_type>.cern.ch (or the instance guessed from the path), creating
    missing directories; without xrdcp an /eos path is written through the FUSE
    mount. Local/AFS destinations are written to <dest>.part and renamed, so a
    partial file never appears under the final name. Returns a record for the
    job status file; raises StageError after the last failed attempt.
    """
    src = Path(src)
    size = src.stat().st_size
    verify = spec.get("verify", "size")
    retries = max(1, int(spec.get("stage_retries", 3)))
    use_xrd = (str(dest).startswith("root://") or
               (str(dest).startswith("/eos/") and shutil.which("xrdcp") is not None))
    target = _endpoint_url(dest, spec.get("eos_type")) if use_xrd else str(dest)
    t0, last = time.time(), ""
    for attempt in range(1, retries + 1):
        try:
            if use_xrd:
                cmd = ["xrdcp", "--force", "--nopbar", "--path", str(src), target]
                if verify == "adler32":
                    cmd[1:1] = ["--cksum", "adler32:source"]
                out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     universal_newlines=True)
                if out.returncode != 0:
                    raise StageError(out.stdout.strip()[-500:])
                if verify in ("size", "adler32"):
                    remote = _remote_size(target)
                    if remote is not None and remote != size:
                        raise StageError("size mismatch after xrdcp: %s != %s" % (remote, size))
            else:
                Path(target).parent.mkdir(parents=True, exist_ok=True)
                part = target + ".part"
                shutil.copyfile(str(src), part)
                if verify != "none" and os.path.getsize(part) != size:
                    raise StageError("size mismatch after copy: %s" % part)
                os.replace(part, target)
            return {"source": str(src), "destination": target, "bytes": size, "attempts": attempt,
                    "seconds": round(time.time() - t0, 1), "method": "xrdcp" if use_xrd else "copy",
                    "verify": verify}
        except (StageError, OSError) as exc:
            last = str(exc)
            print("[lxhtc] transfer attempt %d/%d failed: %s -> %s: %s" % (attempt, retries, src, target, last),
                  flush=True)
            if attempt < retries:
                time.sleep(min(60, 10 * attempt))
    raise StageError("transfer failed after %d attempts: %s -> %s: %s" % (retries, src, target, last))


def prepare_from_module(module_path, task_dir=None, args=None, replace=False, overrides=None):
    """fccanalysis-style declarative task: a Python module that defines

        TASK = {"name": ..., "command": ..., "flavour": ..., ...}   # any DEFAULTS key
        def jobs(args):            # args: list of extra CLI strings (may be ignored)
            yield {"id": ..., "args": [...], "outputs": [...], "stage_out": [...], ...}

    and optionally TASK_DIR (default: <module dir>/condor_tasks/<name>).
    The job list is regenerated; status/ and logs/ of existing jobs are kept so
    already-done jobs are not rerun by `submit --state missing`."""
    import importlib.util
    module_path = Path(module_path).resolve()
    spec = importlib.util.spec_from_file_location("lxhtc_task_module", str(module_path))
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(module_path.parent))
    spec.loader.exec_module(mod)
    settings = dict(getattr(mod, "TASK"))
    settings.update({k: v for k, v in (overrides or {}).items() if v is not None})
    settings.setdefault("name", module_path.stem)
    target = task_dir or getattr(mod, "TASK_DIR", None) or (module_path.parent / "condor_tasks" / settings["name"])
    jobs = list(mod.jobs(args or []))
    t = Task.create(target, overwrite_jobs=True, **settings)
    t.add_jobs(jobs)
    meta = {"module": str(module_path), "args": args or [], "prepared": _now(), "n_jobs": len(jobs)}
    (t.dir / "prepared_from.json").write_text(json.dumps(meta, indent=2) + "\n")
    return t


def cmd_check(_args):
    rows = []
    def add(name, ok, detail=""):
        rows.append((name, "ok" if ok else "MISSING", detail))
    for tool in ("condor_submit", "condor_q", "xrdcp", "xrdfs", "eos", "klist"):
        add(tool, shutil.which(tool) is not None, shutil.which(tool) or "")
    klist = subprocess.run(["klist", "-s"]).returncode == 0 if shutil.which("klist") else False
    add("kerberos ticket", klist, "run kinit if missing (AFS/EOS access from jobs)")
    cwd = os.getcwd()
    add("cwd on AFS", cwd.startswith("/afs/"), cwd)
    if shutil.which("haggis"):
        out = subprocess.run(["haggis", "rights"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             universal_newlines=True)
        add("haggis rights", out.returncode == 0, " ".join(out.stdout.split())[:200])
    for r in rows:
        print("%-18s %-8s %s" % r)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("submit"); p.add_argument("task"); p.add_argument("--dry-run", action="store_true")
    p.add_argument("--state", default="missing", choices=["missing", "failed", "all"])
    p.add_argument("--ids", nargs="*")
    p = sub.add_parser("status"); p.add_argument("task"); p.add_argument("--json", action="store_true")
    p.add_argument("-v", "--verbose", action="store_true", help="one line per job")
    p = sub.add_parser("logs"); p.add_argument("task"); p.add_argument("jobid")
    p.add_argument("--err", action="store_true"); p.add_argument("--tail", type=int, default=40)
    p = sub.add_parser("local"); p.add_argument("task"); p.add_argument("-j", "--jobs", type=int, default=1)
    p.add_argument("--state", default="missing", choices=["missing", "failed", "all"])
    p.add_argument("--ids", nargs="*")
    p = sub.add_parser("outputs"); p.add_argument("task")
    sub.add_parser("check")
    p = sub.add_parser("prepare", help="build/refresh a task dir from a declarative task module")
    p.add_argument("module"); p.add_argument("--task-dir")
    p.add_argument("--output-dir", help="override TASK output_dir (final destination of produced files)")
    p.add_argument("--eos-type", help="override TASK eos_type (eoslhcb, eosuser, eospublic, ...)")
    p.add_argument("--flavour", help="override TASK flavour (JobFlavour)")
    p.add_argument("-a", "--arg", dest="module_args", action="append", default=[],
                   help="argument passed to the module's jobs(args); repeatable")
    p = sub.add_parser("init"); p.add_argument("task"); p.add_argument("--command", required=True)
    p.add_argument("--flavour", default="longlunch"); p.add_argument("--accounting-group")
    p.add_argument("--cpus", type=int, default=1); p.add_argument("--memory", default="2 GB")
    p = sub.add_parser("_exec"); p.add_argument("task"); p.add_argument("jobid")
    p.add_argument("--local", action="store_true")
    a = ap.parse_args(argv)

    if a.cmd == "check":
        return cmd_check(a)
    if a.cmd == "prepare":
        t = prepare_from_module(a.module, a.task_dir, a.module_args,
                                overrides={"output_dir": a.output_dir, "eos_type": a.eos_type,
                                           "flavour": a.flavour})
        print("prepared %s with %d jobs" % (t.dir, len(t.jobs())))
        print("next: lxhtc.py local %s --ids <one id>   then   lxhtc.py submit %s --dry-run" % (t.dir, t.dir))
        return 0
    if a.cmd == "init":
        Task.create(a.task, command=a.command, flavour=a.flavour, accounting_group=a.accounting_group,
                    request_cpus=a.cpus, request_memory=a.memory)
        print("created %s/task.json; add jobs to %s/jobs.jsonl (one JSON object per line)" % (a.task, a.task))
        return 0
    t = Task(a.task)
    if a.cmd == "_exec":
        return t.execute(a.jobid, local=a.local)
    if a.cmd == "submit":
        t.submit(a.state, a.ids, a.dry_run)
    elif a.cmd == "local":
        return 1 if t.run_local(a.state, a.ids, a.jobs) else 0
    elif a.cmd == "status":
        s = t.summary()
        if a.json:
            print(json.dumps(s, indent=2))
        else:
            print("%s  (%d jobs)  %s" % (s["task"], s["jobs"],
                                         "  ".join("%s=%d" % kv for kv in sorted(s["counts"].items()))))
            if s["output_root"]:
                print("outputs: %s" % s["output_root"])
            if s["failed"]:
                print("failed: %s" % " ".join(s["failed"][:50]))
                print("inspect: lxhtc.py logs %s <id> --err ; resubmit: lxhtc.py submit %s --state failed"
                      % (a.task, a.task))
        if a.verbose:
            for jid, st in sorted(t.states().items()):
                rec = t.status(jid) or {}
                print("  %-30s %-10s %s %s" % (jid, st, rec.get("host", ""), rec.get("error", "")))
    elif a.cmd == "logs":
        p = t.dir / "logs" / ("%s.%s" % (a.jobid, "err" if a.err else "out"))
        print("==> %s" % p)
        if p.exists():
            print("".join(p.read_text(errors="replace").splitlines(True)[-a.tail:]))
        st = t.status(a.jobid)
        print("==> status: %s" % (json.dumps(st, indent=2) if st else "none"))
    elif a.cmd == "outputs":
        for j in t.jobs():
            for o in j.get("outputs", []):
                print("%-4s %s" % ("ok" if _exists_nonempty(o) else "--", o))
    return 0


if __name__ == "__main__":
    sys.exit(main())
