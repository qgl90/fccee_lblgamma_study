"""Batch bookkeeping: job lists, queue errors, server choice, chunk reuse, toy directories. No Condor or EOS needed."""
import hashlib
import json
import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools/lxplus_htcondor"))
import lxhtc  # noqa: E402


def program(folder, name, body):
    folder.mkdir(exist_ok=True)
    p = folder / name
    p.write_text("#!/bin/sh\n" + body + "\n")
    p.chmod(p.stat().st_mode | stat.S_IXUSR)


def task(tmp_path, ids=("a_0", "a_1", "b_0")):
    t = lxhtc.Task.create(tmp_path / "task", command="true {args}")
    t.add_jobs([{"id": i, "args": ["old"], "meta": {"sample": i[0]}} for i in ids])
    return t


def test_other_jobs_survive_and_selection_is_restricted(tmp_path):
    t = task(tmp_path)
    t.replace_jobs([{"id": "b_0", "args": ["new"]}], keep={"a_0", "a_1"})
    assert {j["id"]: j["args"] for j in t.jobs()} == {"a_0": ["old"], "a_1": ["old"], "b_0": ["new"]}
    assert [j["id"] for j in t.select("all", among=["b_0"])] == ["b_0"]


def test_failed_queue_query_is_an_error(tmp_path, monkeypatch):
    t = task(tmp_path)
    (t.dir / "submissions.jsonl").write_text(json.dumps({"cluster": 1, "ids": ["a_0"]}) + "\n")
    program(tmp_path / "bin", "condor_q", "echo down >&2; exit 1")
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    with pytest.raises(SystemExit, match="condor_q failed"):
        t.select("missing")


def test_failed_submission_restores_status(tmp_path, monkeypatch):
    t = task(tmp_path, ids=("a_0",))
    record = t.dir / "status/a_0.json"
    record.write_text('{"state": "failed"}')
    program(tmp_path / "bin", "condor_submit", "exit 1")
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    monkeypatch.setattr(lxhtc.Task, "preflight", lambda self, jobs: [])   # tmp_path is not on AFS
    with pytest.raises(SystemExit, match="condor_submit failed"):
        t.submit("all")
    assert json.loads(record.read_text()) == {"state": "failed"}


@pytest.mark.parametrize("path", ["/eos/lhcb/x/f", "/eos/user/r/f", "/eos/home-r/f", "/eos/experiment/fcc/f"])
def test_eos_server_agrees_with_python(path):
    out = subprocess.run(["bash", "-c", f'source "{REPO}/scripts/eos_endpoint.sh"; eos_server {path}'],
                         stdout=subprocess.PIPE, universal_newlines=True, check=True).stdout.strip()
    assert lxhtc._xrootd_url(path, None).startswith(out + "//")


def test_toy_directory_is_not_reused(tmp_path):
    (tmp_path / "in").mkdir()
    (tmp_path / "in/Lb2LG_ForGeneration.input").write_text("nData (S+B, 4700-6500 MeV) = 10\n")
    (tmp_path / "out/job_0").mkdir(parents=True)
    r = subprocess.run(["bash", str(REPO / "rootfit_mh/studies/run_fccee_toys.sh"), str(tmp_path / "in"),
                        str(tmp_path / "out"), "1", "1", "1"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    assert r.returncode != 0
    assert "already holds toys" in r.stderr


def test_chunk_made_with_another_decay_file_is_not_reused(tmp_path):
    dec = tmp_path / "x.dec"
    dec.write_text("End\n")
    cards = ["cards/p8_ee_Zbb_ecm91_EVTGEN.cmd", "cards/card_IDEA.tcl", "cards/edm4hep_IDEA.tcl"]
    out, logs = tmp_path / "out", tmp_path / "logs"
    (out / "chunks").mkdir(parents=True)
    logs.mkdir()
    (out / "chunks/Test_nev10_chunk0_IDEA_edm4hep.root").write_text("not checked before the provenance")
    def digest(p):
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()
    def run(decay_hash):
        lines = ["sample=Test chunk=0 total_events=10 chunk_events=10 seed=5", f"input={dec} sha256={decay_hash}"]
        lines += [f"input={c} sha256={digest(REPO / c)}" for c in cards]
        lines += ["signal_pdg=5122 signal_alias=Lambdab0_SIGNAL stack=/no/such/stack.sh host=h output_tag=IDEA detector_scenario=unset"]
        (logs / "Test_nev10_chunk0.production.log").write_text("\n".join(lines) + "\n")
        env = {k: v for k, v in os.environ.items() if k != "KEY4HEP_STACK"}
        env.update(LB_DECAY_FILE=str(dec), LB_DELPHES_OUTPUT_DIR=str(out), LB_PRODUCTION_LOG_DIR=str(logs),
                   GEN_SETUP="/no/such/stack.sh")
        return subprocess.run(["bash", str(REPO / "scripts/produce_chunk.sh"), "Test", "0", "5", "10", "10"], env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True).stderr
    assert "generated with other settings" in run("0" * 64)
    assert "generated with other settings" not in run(digest(dec))
