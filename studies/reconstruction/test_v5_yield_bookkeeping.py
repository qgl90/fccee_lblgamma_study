"""Yields: cached tables follow today's rates, and totals are withheld when a sample is missing."""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "scripts")]
import fccstudy  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402


def test_cached_table_uses_current_weight(tmp_path, monkeypatch):
    sample = next(iter(tables.SAMPLE_DIRS))
    stage2, cache = tmp_path / "s2", tmp_path / "cache"
    (stage2 / tables.SAMPLE_DIRS[sample]).mkdir(parents=True)
    f = stage2 / tables.SAMPLE_DIRS[sample] / "a.root"
    f.write_text("x")
    Path(str(f) + ".stage2.json").write_text("{}")
    cache.mkdir()
    pd.DataFrame({"lb_mass": [5.6], "weight": [1.0]}).to_parquet(cache / f"{sample}.parquet")
    (cache / f"{sample}.json").write_text(json.dumps(
        {"manifest": tables._file_manifest([f]), "branches": tables.BRANCHES + tables.DERIVED, "info": {"events_processed": 100}}))
    monkeypatch.setattr(tables, "weights_per_generated_event", lambda *a: ({sample: 700.0}, None))
    frame, _ = tables.load_sample(sample, stage2_dir=stage2, cache_dir=cache)
    assert frame.weight.tolist() == [7.0]


def test_missing_background_withholds_totals(tmp_path, monkeypatch):
    import scan_v5_stage2_fom as scan
    (tmp_path / "signal").mkdir()
    f = tmp_path / "signal/a.root"
    f.write_text("x")
    Path(str(f) + ".stage2.json").write_text("{}")
    (tmp_path / "training_summary.json").write_text("{}")
    study = fccstudy.Study.__new__(fccstudy.Study)
    study.name, study.out = "t", tmp_path / "out"
    study.cfg = {"selection": {"scenario": "s", "bdt_cut": 0.5}, "stage2": {"model_dir": str(tmp_path)},
                 "normalisation": {"constants": {}}}
    common = {"type": "forced", "normalisation": [10.0], "stage2_label": "none", "partition": "all"}
    study.samples = {"sig": dict(common, role="signal", stage2_dir=str(tmp_path / "signal")),
                     "zbb": dict(common, role="background", stage2_dir=str(tmp_path / "absent"))}
    frame = pd.DataFrame({"lb_mass": [5.6], "v5_bdt_score": [0.9], "lb_truth_matched": [1], "weight": [2.0],
                          "source_file": ["a"], "stage1_entry": [0]})
    monkeypatch.setattr(tables, "load_files", lambda *a: (frame, {"events_processed": 5}))
    monkeypatch.setattr(scan, "selected", lambda fr, s: fr.lb_mass > 0)
    monkeypatch.setattr(study, "record", lambda *a, **k: None, raising=False)
    result = study.yields(1)
    assert result["missing_samples"] == ["zbb"]
    assert result["summary"]["S"] == 2.0
    assert result["summary"]["fom_conservative"] is None
