#!/usr/bin/env python3
"""Drive one decay study through the nominal v5 chain from a study YAML.

    myenv/bin/python scripts/fccstudy.py STUDY.yaml plan
    myenv/bin/python scripts/fccstudy.py STUDY.yaml stage0 prepare|local|submit|status [opts]
    myenv/bin/python scripts/fccstudy.py STUDY.yaml stage1 prepare|local|submit|status [opts]
    myenv/bin/python scripts/fccstudy.py STUDY.yaml stage2 prepare|local|submit|status [opts]
    myenv/bin/python scripts/fccstudy.py STUDY.yaml yields [--workers N]

Stages (each one lxhtc task under <task_root>/<stage>, outputs under <output_root>/<stage>):
  stage0  EvtGen+Pythia+Delphes for every `type: forced` sample (scripts/produce_chunk.sh)
  stage1  v5 reconstruction + truth + flavour tagging, one job per input chunk
          (scripts/stage1_v5_job.sh -> fccanalysis --batch, in scratch, staged out)
  stage2  frozen v5 BDT scoring + storage filter (scripts/condor_v5_stage2_worker.sh)
  yields  final selection and normalised expected yields, written to
          <output_root>/yields/<selection>.json with full sample provenance

Options for prepare/local/submit: --samples a,b  ;  local: -j N, --ids ... ;
submit: --dry-run, --state missing|failed|all. Every prepare rewrites the job
list but keeps finished-job status, so reruns only redo what is missing.
See docs/agents/DECAY_STUDY_WORKFLOW.md and skills/fcc-decay-study/SKILL.md.
"""
import argparse
import datetime as dt
import glob
import hashlib
import itertools
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools/lxplus_htcondor"))
import lxhtc  # noqa: E402

SYSTEM_PYTHON = "/usr/bin/python3"
TRAINING_LABELS = ("signal", "zbb", "zcc", "zss")   # = stage2_v5_filter.TRAINED_SAMPLES


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git_rev():
    try:
        rev = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
        dirty = subprocess.call(["git", "-C", str(REPO), "diff", "--quiet", "HEAD"]) != 0
        return rev + ("+dirty" if dirty else "")
    except Exception:  # noqa: BLE001
        return "unknown"


_CENTRAL_CONFIG = None


def central_config():
    global _CENTRAL_CONFIG
    if _CENTRAL_CONFIG is None:
        _CENTRAL_CONFIG = json.loads((REPO / "config/central_configuration.json").read_text())
    return _CENTRAL_CONFIG


def to_xrootd(path):
    p = str(path)
    if p.startswith("/eos/"):
        return lxhtc._xrootd_url(p)
    return p


class Study:
    def __init__(self, path):
        self.path = Path(path).resolve()
        self.cfg = yaml.safe_load(self.path.read_text())
        c = self.cfg
        self.name = c["study"]
        self.out = Path(os.path.expandvars(c["output_root"]))
        self.tasks = Path(os.path.expandvars(c.get("task_root", REPO / "work/condor_tasks" / self.name)))
        self.samples = c["samples"]
        for name, s in self.samples.items():
            s.setdefault("type", "forced")
            if s["type"] not in ("forced", "central", "edm4hep"):
                raise ValueError(f"{name}: type must be forced, central or edm4hep")
            # The BDT training labels carry the training/validation/test split, which is only
            # meaningful for the exact frozen training files. New productions get a neutral label.
            if "stage2_label" not in s:
                s["stage2_label"] = name if name not in TRAINING_LABELS else f"new_{name}"
            elif s["stage2_label"] in TRAINING_LABELS and s["type"] != "edm4hep":
                raise ValueError(f"{name}: stage2_label {s['stage2_label']!r} is a BDT training label; "
                                 "use it only for the frozen training outputs (type: edm4hep + stage2_dir)")

    def select(self, names):
        if not names:
            return list(self.samples)
        bad = set(names) - set(self.samples)
        if bad:
            raise SystemExit(f"unknown samples {sorted(bad)}; known: {list(self.samples)}")
        return names

    # ---------------- provenance ----------------
    def manifest_path(self):
        return self.out / "study_manifest.json"

    def record(self, stage, payload):
        self.out.mkdir(parents=True, exist_ok=True)
        m = json.loads(self.manifest_path().read_text()) if self.manifest_path().exists() else {}
        m.setdefault("study", self.name)
        m["study_config"] = {"path": str(self.path), "sha256": sha256(self.path)}
        m.setdefault("stages", {})[stage] = dict(payload, recorded=now(), repo_revision=git_rev())
        self.manifest_path().write_text(json.dumps(m, indent=2) + "\n")

    # ---------------- detector scenarios ----------------
    def scenario_name(self, name):
        s = self.samples[name]
        g = self.cfg.get("generation", {})
        return s.get("detector_scenario", g.get("detector_scenario"))

    def detector_scenario(self, name):
        scenario_name = self.scenario_name(name)
        if not scenario_name:
            return None
        scenarios = central_config().get("generation_scenarios", {})
        if scenario_name not in scenarios:
            raise ValueError(f"{name}: unknown detector_scenario {scenario_name!r}; "
                             f"known: {sorted(scenarios)}")
        return scenarios[scenario_name]

    def output_tag(self, name):
        s = self.samples[name]
        g = self.cfg.get("generation", {})
        tag = s.get("output_tag", g.get("output_tag"))
        if tag is None:
            scenario = self.detector_scenario(name)
            tag = scenario.get("output_tag", "IDEA") if scenario else "IDEA"
        if not tag or any(ch not in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-" for ch in str(tag)):
            raise ValueError(f"{name}: invalid output_tag {tag!r}")
        return str(tag)

    # ---------------- stage 0 ----------------
    def stage0_output(self, name, chunk):
        s = self.samples[name]
        total = s["events_per_chunk"] * s["chunks"]
        tag = self.output_tag(name)
        return self.out / "stage0" / name / "chunks" / f"{name}_nev{total}_chunk{chunk}_{tag}_edm4hep.root"

    def stage0_jobs(self, names):
        g = self.cfg.get("generation", {})
        for name in names:
            s = self.samples[name]
            if s["type"] != "forced":
                continue
            scenario = self.detector_scenario(name)
            scenario_name = self.scenario_name(name)
            total = s["events_per_chunk"] * s["chunks"]
            tag = self.output_tag(name)
            for chunk in range(s["chunks"]):
                env = {"LB_DECAY_FILE": s["decay_file"],
                       "LB_DELPHES_OUTPUT_DIR": str(self.out / "stage0" / name),
                       "LB_PRODUCTION_LOG_DIR": str(self.out / "stage0" / name / "logs"),
                       "LB_OUTPUT_TAG": tag}
                if scenario_name:
                    env["LB_DETECTOR_SCENARIO"] = str(scenario_name)
                for key, var in (("signal_pdg", "LB_SIGNAL_PDG"), ("signal_alias", "LB_SIGNAL_ALIAS"),
                                 ("pythia_card", "LB_PYTHIA_CARD"), ("delphes_card", "LB_DELPHES_CARD"),
                                 ("edm4hep_card", "LB_EDM4HEP_CARD"), ("setup", "GEN_SETUP")):
                    val = s.get(key, g.get(key))
                    if scenario is not None:
                        # The named scenario is authoritative for card/stack; a stale study
                        # YAML card must not silently override the central registry.
                        if key in ("delphes_card", "edm4hep_card"):
                            val = scenario.get(key)
                        elif key == "setup":
                            val = central_config()["software"]["generation"]["stacks"][scenario["stack"]]["setup"]
                    if val is not None:
                        env[var] = str(val)
                yield {"id": f"{name}_chunk{chunk}",
                       "args": [name, chunk, s["seed_base"] + chunk, s["events_per_chunk"], total],
                       "env": env, "outputs": [str(self.stage0_output(name, chunk))],
                       "meta": {"sample": name, "chunk": chunk, "detector_scenario": scenario_name}}

    # ---------------- stage 1 ----------------
    def stage1_inputs(self, name):
        """List of (chunk_id, [input files]) for one sample."""
        s = self.samples[name]
        if s["type"] == "forced":
            return [(i, [str(self.stage0_output(name, i))]) for i in range(s["chunks"])]
        files = sorted(glob.glob(os.path.expandvars(s["input_glob"])))
        if not files:
            raise SystemExit(f"{name}: no inputs match {s['input_glob']}")
        per = int(s.get("files_per_chunk", 1))
        chunks = [files[i:i + per] for i in range(0, len(files), per)]
        if s.get("max_chunks"):
            chunks = chunks[: int(s["max_chunks"])]
        # first_chunk: skip chunks [0, first_chunk) but keep the global chunk ids (e.g. the remaining
        # Zbb files after a BDT training slice)
        return list(enumerate(chunks))[int(s.get("first_chunk", 0)):]

    def calo_designs(self, name):
        """Whole-event calorimeter designs of a sample (stage1.calo_design: one name or a list); [None] = as simulated."""
        value = self.samples[name].get("calo_design", self.cfg.get("stage1", {}).get("calo_design"))
        designs = value if isinstance(value, list) else [value]
        if not designs or len(set(designs)) != len(designs):
            raise ValueError(f"{name}: calo_design must be a name or a list of different names")
        return designs

    @staticmethod
    def design_dir(name, design):
        return f"{name}__{design}" if design else name

    def stage1_output(self, name, chunk, design=None):
        return self.out / "stage1" / self.design_dir(name, design) / f"chunk_{chunk}.root"

    def stage1_jobs(self, names):
        st = self.cfg.get("stage1", {})
        for name in names:
            s = self.samples[name]
            for (chunk, files), design in itertools.product(self.stage1_inputs(name), self.calo_designs(name)):
                out = self.stage1_output(name, chunk, design)
                env = {"LB_NCPUS": str(st.get("ncpus", 4))}
                # whole-event calorimeter emulation, analysis/emulation/stage1.py
                if design:
                    env["CALO_DESIGN"] = str(design)
                for key, var in (("calo_design_table", "CALO_DESIGN_TABLE"),
                                 ("photon_threshold_gev", "CALO_PHOTON_THRESHOLD"),
                                 ("soft_photon_min_gev", "CALO_SOFT_PHOTON_MIN"),
                                 ("flavour_tag_input", "CALO_FLAVOUR_TAG_INPUT")):
                    if design not in (None, "delphes") and s.get(key, st.get(key)) is not None:
                        env[var] = str(s.get(key, st.get(key)))
                reco_config = s.get("reco_config", st.get("reco_config"))  # per-sample override
                if reco_config:
                    env["LB_RECO_CONFIG"] = str(REPO / reco_config)
                if st.get("module"):
                    env["LB_STAGE1_MODULE"] = str(REPO / st["module"])
                # truth-based single-container scenario for the clean B2gg Stage1 path
                container_design = s.get("container_design", st.get("container_design"))
                if container_design:
                    env["GG_CONTAINER_DESIGN"] = str(container_design)
                container_table = s.get("container_design_table", st.get("container_design_table"))
                if container_table:
                    env["GG_CONTAINER_DESIGN_TABLE"] = str(REPO / container_table)
                # field scenarios: FCCAnalyses copy whose vertexing reads FCCANA_BZ (upstream hard-codes 2 T)
                scenario = self.detector_scenario(name)
                scenario_name = self.scenario_name(name)
                fdir, bz = s.get("fccanalyses_dir", st.get("fccanalyses_dir")), s.get("field_bz", st.get("field_bz"))
                if scenario is not None:
                    fdir = scenario.get("fccanalyses_dir")
                    bz = scenario.get("field_bz")
                if fdir:
                    fdir = Path(os.path.expandvars(str(fdir)))
                    if not fdir.is_absolute():
                        fdir = REPO / fdir
                    env["FCCANA_DIR"] = str(fdir)
                if bz is not None:
                    env["FCCANA_BZ"] = str(float(bz))
                # exact input-file entry columns input_entry / input_file_hash (analysis/studies/input_entry.py);
                # PI 2026-12-06: on for every new production (event_entry = rdfentry_ is wrong under MT)
                if s.get("input_entry", st.get("input_entry", False)):
                    env["STAGE1_INPUT_ENTRY"] = "1"
                stage_out, outputs = [["stage1_v5.root", str(out)]], [str(out)]
                # soft BDT storage cut in the job (stage1.bdt_filter: {kind: mode|lb_v5, cut, model_dir})
                bf = s.get("bdt_filter", st.get("bdt_filter"))
                if bf:
                    env["STAGE1_BDT_FILTER"], env["STAGE1_BDT_CUT"] = str(bf["kind"]), str(float(bf["cut"]))
                    if bf.get("model_dir"):
                        env["STAGE1_BDT_MODEL_DIR"] = os.path.expandvars(str(bf["model_dir"]))
                    stage_out.append(["stage1_v5.root.bdt.json", str(out) + ".bdt.json"])
                    outputs.append(str(out) + ".bdt.json")
                yield {"id": f"{self.design_dir(name, design)}_chunk{chunk}",
                       "args": [name, int(s.get("max_events", 0))] + [to_xrootd(f) for f in files],
                       "env": env, "stage_out": stage_out, "outputs": outputs,
                       "meta": {"sample": name, "chunk": chunk, "inputs": files,
                                "detector_scenario": scenario_name, "calo_design": design,
                                "flavour_tag_input": self.flavour_tag_input(design, env, reco_config)}}

    @staticmethod
    def flavour_tag_input(design, env, reco_config):
        """What the job's flavour tagger reads, by the rule of analysis/emulation/stage1.py."""
        config = json.loads((REPO / reco_config).read_text()) if reco_config else {}
        design = design or config.get("calo_design")
        return env.get("CALO_FLAVOUR_TAG_INPUT") or config.get("flavour_tag_input") or (
            "delphes" if design in (None, "delphes") else "emulated")

    # ---------------- stage 2 ----------------
    def stage2_output(self, name, chunk, design=None):
        return self.out / "stage2" / self.design_dir(name, design) / f"chunk_{chunk}.root"

    def stage2_jobs(self, names):
        for name in names:
            s = self.samples[name]
            for (chunk, files), design in itertools.product(self.stage1_inputs(name), self.calo_designs(name)):
                out = self.stage2_output(name, chunk, design)
                job = {"id": f"{self.design_dir(name, design)}_chunk{chunk}",
                       "args": [name, s["stage2_label"], str(self.stage1_output(name, chunk, design)), str(out)],
                       "outputs": [str(out), str(out) + ".stage2.json"],
                       "meta": {"sample": name, "chunk": chunk, "calo_design": design}}
                # Re-processing of a trained sample: key the BDT train/validation/test split
                # on the production Stage-1 path of the same Stage-0 file, so held-out events
                # stay held out (split key = sample label, Stage-1 path, Stage-1 row).
                if s.get("split_source_root") and len(files) == 1:
                    stem = Path(files[0]).name[:-len(".root")]
                    job["env"] = {"V5_STAGE2_SPLIT_SOURCE":
                                  str(Path(os.path.expandvars(s["split_source_root"])) / stem / "chunk_0.root")}
                yield job

    # ---------------- tasks ----------------
    def task(self, stage, names):
        b = self.cfg.get("batch", {})
        st = self.cfg.get(stage, {}) if stage != "stage0" else self.cfg.get("generation", {})
        common = dict(python=SYSTEM_PYTHON, accounting_group=b.get("accounting_group"),
                      want_os=b.get("want_os"), max_retries=b.get("max_retries", 1),
                      flavour=st.get("flavour", {"stage0": "longlunch", "stage1": "workday",
                                                 "stage2": "microcentury"}[stage]))
        if stage == "stage0":
            settings = dict(command=f"cd {REPO} && bash scripts/condor_stage0_worker.sh {{args}}",
                            workdir=str(REPO), request_memory=st.get("memory", "4 GB"),
                            request_disk="2 GB", output_root=str(self.out / "stage0"))
            jobs = list(self.stage0_jobs(names))
        elif stage == "stage1":
            settings = dict(command=f"bash {REPO}/scripts/stage1_v5_job.sh {{args}}",
                            request_cpus=st.get("ncpus", 4), request_memory=st.get("memory", "6 GB"),
                            request_disk="5 GB", output_root=str(self.out / "stage1"))
            jobs = list(self.stage1_jobs(names))
        elif stage == "stage2":
            env = {"V5_STAGE2_MODEL_DIR": st.get("model_dir", ""), "V5_STAGE2_SCORE_CUT": str(st.get("score_cut", 0.4))}
            settings = dict(command=f"bash {REPO}/scripts/condor_v5_stage2_worker.sh {{args}}",
                            env=env, request_memory=st.get("memory", "2500 MB"), request_disk="2 GB",
                            output_root=str(self.out / "stage2"))
            jobs = list(self.stage2_jobs(names))
        else:
            raise ValueError(stage)
        settings.update(common)
        t = lxhtc.Task.create(self.tasks / stage, name=f"{self.name}_{stage}", **settings)
        # Keep the records of jobs that belong to other samples or were already submitted: a queued job reads its own.
        new = {j["id"] for j in jobs}
        selected = set(names)
        submitted = {i for s in lxhtc._read_jsonl(t.dir / "submissions.jsonl") for i in s.get("ids", [])}
        t.replace_jobs(jobs, keep={j["id"] for j in t.jobs() if j["id"] not in new and
                                   (j["id"] in submitted or j.get("meta", {}).get("sample") not in selected)})
        return t, jobs

    # ---------------- yields ----------------
    def numerator(self, name):
        """Product of the sample's normalisation factors (numbers or constant names)."""
        consts = self.cfg["normalisation"]["constants"]
        factors = self.samples[name]["normalisation"]
        value, used = 1.0, []
        for f in factors:
            v = consts[f] if isinstance(f, str) else float(f)
            used.append([f, v])
            value *= float(v)
        return value, used

    def yields(self, workers):
        sys.path.insert(0, str(REPO / "studies/reconstruction"))
        import numpy as np
        import scan_v5_stage2_fom as scan
        import v5_stage2_tables as tables
        sel = self.cfg["selection"]
        scenario, cut = sel["scenario"], float(sel["bdt_cut"])
        window = tuple(sel.get("mass_window", [5.4, 5.9]))
        floor = float(sel.get("floor_events", 3.0))
        model_summary = Path(self.cfg["stage2"]["model_dir"]) / "training_summary.json"
        summary = json.loads(model_summary.read_text())
        result = {"study": self.name, "selection": sel, "created": now(), "repo_revision": git_rev(),
                  "model_dir": self.cfg["stage2"]["model_dir"], "samples": {}, "missing_samples": []}
        for name, s in self.samples.items():
            role = s.get("role", "background")
            if not s.get("stage2_dir") and self.calo_designs(name) != [None]:
                raise SystemExit(f"{name}: yields per calo_design need an explicit stage2_dir "
                                 f"(outputs: {[str(self.stage2_output(name, 0, d).parent) for d in self.calo_designs(name)]})")
            sdir = Path(os.path.expandvars(s["stage2_dir"])) if s.get("stage2_dir") else self.out / "stage2" / name
            files = sorted(f for f in sdir.glob("*.root") if Path(str(f) + ".stage2.json").is_file())
            if not files:
                print(f"[{name}] no Stage-2 outputs in {sdir}; skipped")
                result["missing_samples"].append(name)
                continue
            num, used = self.numerator(name)
            frame, info = tables.load_files(files, s["stage2_label"], num, summary, workers)
            mask = scan.selected(frame, scenario) & frame.lb_mass.between(*window).to_numpy()
            mask &= frame.v5_bdt_score.to_numpy() > cut
            truth = s.get("truth", {"signal": "matched", "acceptance": "matched",
                                    "background": "unmatched"}.get(role, "all"))
            if truth == "matched":
                mask &= (frame.lb_truth_matched == 1).to_numpy()
            elif truth == "unmatched":
                mask &= (frame.lb_truth_matched != 1).to_numpy()
            partition = s.get("partition", "test" if s["stage2_label"] in tables.TRAINED else "all")
            frac = 1.0
            if partition != "all":
                code = {"validation": 1, "test": 2}[partition]
                mask &= (frame.v5_bdt_split == code).to_numpy()
                frac = info["split_fraction"][str(code)]
            w = frame.weight.to_numpy()[mask] / frac
            raw = int(mask.sum())
            unit = num / info["events_processed"] / frac   # also defined when no candidate survives
            expected = float(w.sum())
            rec = {"role": role, "truth": truth, "partition": partition, "partition_fraction": frac,
                   "expected": expected, "raw_candidates": raw,
                   "raw_events": int(frame.loc[mask, ["source_file", "stage1_entry"]].drop_duplicates().shape[0]),
                   "stat_rel_uncertainty": (1 / math.sqrt(raw)) if raw else None,
                   "weight_per_candidate": unit, "numerator": num, "normalisation_factors": used,
                   "stage2_dir": str(sdir), "inputs": info}
            if role == "background" and raw < floor:
                rec["expected_floor"] = floor * unit
                rec["note"] = f"fewer than {floor:g} raw candidates: use expected_floor as conservative estimate"
            if role in ("signal", "acceptance"):
                rec["efficiency_per_generated_event"] = raw / frac / info["events_processed"]
            result["samples"][name] = rec
            print(f"[{name:28s}] {role:11s} expected={expected:14.1f} raw={raw:8d} "
                  f"processed={info['events_processed']}")
        sig = [r["expected"] for r in result["samples"].values() if r["role"] == "signal"]
        bkg = [r.get("expected_floor", r["expected"]) for r in result["samples"].values() if r["role"] == "background"]
        feed = [r["expected"] for r in result["samples"].values() if r["role"] == "feeddown"]
        if sig:
            s_, b_ = sum(sig), sum(bkg)
            result["summary"] = {"S": s_, "B_conservative": b_, "feeddown": sum(feed),
                                 "fom_conservative": s_ / math.sqrt(s_ + b_) if s_ + b_ > 0 else None,
                                 "fom_with_feeddown": s_ / math.sqrt(s_ + b_ + sum(feed)) if s_ + b_ > 0 else None}
            if result["missing_samples"]:   # totals without them would look better than they are
                result["summary"].update(B_conservative=None, feeddown=None, fom_conservative=None, fom_with_feeddown=None,
                                         note="no totals: missing " + ", ".join(result["missing_samples"]))
            print(json.dumps(result["summary"], indent=2))
        outdir = self.out / "yields"
        outdir.mkdir(parents=True, exist_ok=True)
        path = outdir / f"{sel.get('name', scenario)}.json"
        path.write_text(json.dumps(result, indent=2, default=float) + "\n")
        self.record("yields", {"output": str(path)})
        print(f"wrote {path}")
        return result


def plan(study):
    print(f"study {study.name}\n  config  {study.path}\n  outputs {study.out}\n  tasks   {study.tasks}")
    for name, s in study.samples.items():
        if s["type"] == "forced":
            what = f"forced {s['decay_file']} {s['chunks']}x{s['events_per_chunk']} seeds {s['seed_base']}+"
        else:
            what = f"{s['type']} {s.get('input_glob')} files/chunk={s.get('files_per_chunk', 1)} " \
                   f"max_chunks={s.get('max_chunks', 'all')} max_events={s.get('max_events', 'all')}"
        print(f"  - {name:28s} role={s.get('role', 'background'):11s} label={s['stage2_label']:14s} {what}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("study")
    ap.add_argument("stage", choices=["plan", "stage0", "stage1", "stage2", "yields"])
    ap.add_argument("action", nargs="?", default="status", choices=["prepare", "local", "submit", "status"])
    ap.add_argument("--samples", default="")
    ap.add_argument("-j", "--jobs", type=int, default=1)
    ap.add_argument("--ids", nargs="*")
    ap.add_argument("--state", default="missing", choices=["missing", "failed", "all"])
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    study = Study(a.study)
    if a.stage == "plan":
        return plan(study)
    if a.stage == "yields":
        study.yields(a.workers)
        return 0
    names = study.select([n for n in a.samples.split(",") if n])
    if a.action == "status":
        t = lxhtc.Task(study.tasks / a.stage)
        if not (t.dir / "task.json").exists():
            raise SystemExit(f"no task yet: run `{a.stage} prepare`")
        print(json.dumps(t.summary(), indent=2))
        return 0
    t, jobs = study.task(a.stage, names)
    print(f"{a.stage}: {len(jobs)} jobs in {t.dir}")
    study.record(a.stage, {"task_dir": str(t.dir), "samples": names, "n_jobs": len(jobs),
                           "calo_designs": {n: study.calo_designs(n) for n in names} if a.stage != "stage0" else None,
                           "output_root": t.spec["output_root"]})
    if a.action == "local":
        failed = t.run_local(a.state, a.ids, a.jobs, among=[j["id"] for j in jobs])
        print(json.dumps(t.summary(), indent=2))
        return 1 if failed else 0
    if a.action == "submit":
        t.submit(a.state, a.ids, a.dry_run, among=[j["id"] for j in jobs])
    return 0


if __name__ == "__main__":
    sys.exit(main())
