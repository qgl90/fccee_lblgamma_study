"""Scenario settings of the Stage 1 jobs and the design loop of scripts/fccstudy.py (pytest, no ROOT)."""
import json
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(REPO / "analysis"), str(REPO / "scripts")]
from emulation import calo_container as calo, stage1  # noqa: E402
import fccstudy  # noqa: E402

V6 = sorted((REPO / "config").glob("*_reco_v6.json")) + [REPO / "config/b2gammagamma_reco_v6_calo.json"]


@pytest.fixture(autouse=True)
def clean_environment(monkeypatch):
    for name in ("DESIGN", "DESIGN_TABLE", "PHOTON_THRESHOLD", "SOFT_PHOTON_MIN", "FLAVOUR_TAG_INPUT"):
        monkeypatch.delenv(f"CALO_{name}", raising=False)
    return monkeypatch


def test_no_design_is_the_untouched_event():
    s = stage1.scenario({})
    assert s == (None, None, None, False) and not stage1.includes(s) and not stage1.branches(s)
    assert stage1.scenario({"calo_design": "delphes", "photon_threshold_gev": 0.2}).design is None


def test_environment_wins_and_threshold_is_applied(clean_environment):
    clean_environment.setenv("CALO_DESIGN", "cld")
    s = stage1.scenario({"calo_design": "best", "photon_threshold_gev": 0.2, "soft_photon_min_gev": 0.5})
    assert (s.design["name"], s.design["threshold_gev"], s.soft_photon_min) == ("cld", 0.2, 0.5)
    assert s.table == stage1.DEFAULT_TABLE and "calo_photon_threshold" in stage1.branches(s)


@pytest.mark.parametrize("config", [
    {"calo_design": "nope"}, {"calo_design": "cld", "calo_designs": "x"}, {"calo_design": "cld", "container_design": "x"},
    {"calo_design": "cld", "smearing_scenarios": ["x"]}, {"flavour_tag_input": "emulated"},
    {"calo_design": "cld", "flavour_tag_input": "other"}])
def test_bad_settings_are_errors(config):
    with pytest.raises(ValueError):
        stage1.scenario(config)


def test_tagger_input_default(clean_environment):
    assert stage1.scenario({"calo_design": "cld"}).tag_emulated
    assert not stage1.scenario({"calo_design": "delphes"}).tag_emulated
    assert not stage1.scenario({"calo_design": "cld", "flavour_tag_input": "delphes"}).tag_emulated
    clean_environment.setenv("CALO_FLAVOUR_TAG_INPUT", "delphes")
    assert not stage1.scenario({"calo_design": "cld"}).tag_emulated


def test_tagger_input():
    view = calo.NOMINAL._replace(particles="emulated_particles")
    for tag, expected in (("delphes", calo.NOMINAL.particles), ("emulated", "emulated_particles")):
        s = stage1.scenario({"calo_design": "cld", "flavour_tag_input": tag})
        assert stage1.tag_particles(s, view) == expected


@pytest.mark.parametrize("path", V6, ids=lambda p: p.name)
def test_v6_configs_load_for_every_design(path):
    config = json.loads(path.read_text())
    for name in calo.load_table(stage1.DEFAULT_TABLE):
        assert stage1.scenario({**config, "calo_design": name}).design["name"] == name


def study(tmp_path, design):
    s = object.__new__(fccstudy.Study)
    s.out, s.cfg = tmp_path, {"stage1": {"calo_design": design, "photon_threshold_gev": 0.2}}
    s.samples = {"a": {"files": ["/x/f.root"]}}
    s.stage1_inputs = lambda name: [(0, ["/x/f.root"])]
    return s


def test_study_makes_one_job_and_output_per_design(tmp_path):
    s = study(tmp_path, ["delphes", "cld"])
    jobs = list(s.stage1_jobs(["a"]))
    assert [j["id"] for j in jobs] == ["a__delphes_chunk0", "a__cld_chunk0"]
    assert [j["env"].get("CALO_PHOTON_THRESHOLD") for j in jobs] == [None, "0.2"]
    assert len({o for j in jobs for o in j["outputs"]}) == sum(len(j["outputs"]) for j in jobs)
    assert [j["meta"]["calo_design"] for j in jobs] == ["delphes", "cld"]
    assert [j["meta"]["flavour_tag_input"] for j in jobs] == ["delphes", "emulated"]


def test_study_without_design_keeps_the_old_names(tmp_path):
    job, = study(tmp_path, None).stage1_jobs(["a"])
    assert job["id"] == "a_chunk0" and "CALO_DESIGN" not in job["env"]
    assert job["outputs"][0].endswith("stage1/a/chunk_0.root")


def test_duplicate_designs_are_an_error(tmp_path):
    with pytest.raises(ValueError):
        study(tmp_path, ["cld", "cld"]).calo_designs("a")
