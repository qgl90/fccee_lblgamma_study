"""The toy fit must return unit-width pulls: exact minimum and errors from -ln L."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from toy_fit_charged import fit_data  # noqa: E402


def test_pull_width_and_mean():
    rng = np.random.default_rng(3)
    x = np.linspace(0, 1, 30)
    shapes = [np.exp(-.5 * ((x - m) / .05) ** 2) for m in (.3, .7)] + [x ** k for k in range(6)] + \
             [np.exp(-.5 * ((x - m) / .2) ** 2) for m in (.1, .25, .4, .55, .75, .9)]
    design = np.column_stack(shapes) * 1e5 + 1e3
    sigma = np.array([.1, .15, .5] * 2)
    mu = design @ np.ones(14)
    pulls = []
    for _ in range(400):
        theta, error, _ = fit_data(design, rng.poisson(mu).astype(float), sigma, centre=rng.normal(1, sigma))
        pulls.append((theta[:2] - 1) / error[:2])
    pulls = np.array(pulls)
    assert np.all(np.abs(pulls.mean(0)) < .2)
    assert np.all(np.abs(pulls.std(0) - 1) < .12)


def test_one_candidate_per_event_ranked_before_other_cuts(tmp_path, monkeypatch):
    """Exclusive templates: the best candidate decides the region, and an event counts once."""
    import csv
    import json
    import exclusive_background_templates as ebt
    monkeypatch.setattr(ebt, "MODES", {"m": dict(label="m", bf=1., pdg="x", generated=10)})

    class Model:
        def __init__(self, **k): pass
        def load_model(self, p): pass
        def predict_proba(self, x): return np.column_stack([1 - x[:, 0], x[:, 0]])
    monkeypatch.setattr(ebt, "XGBClassifier", Model)
    (tmp_path / "model").mkdir()
    (tmp_path / "model/report.json").write_text(json.dumps({"features": ["f"]}))
    (tmp_path / "sig.json").write_text(json.dumps(
        {"signal_templates": {"mass_edges_gev": [0, 5, "inf"], "score_edges": [0, .5, 1], "bdt_threshold": .5}}))
    (tmp_path / "root/m/c0").mkdir(parents=True)
    columns = "input_file event_entry f lepton_flavour m_corr pass_same_hemi pass_b_proxy pass_all pass_neutral_veto_500".split()
    with open(tmp_path / "root/m/c0/candidates.csv", "w") as fh:
        w = csv.writer(fh)
        w.writerow(columns)
        w.writerow(["a", 1, .9, "11.0", 5.3, 1, 1, 0, 0])   # best, fails the later cuts: decides the event
        w.writerow(["a", 1, .4, "11.0", 5.3, 1, 1, 1, 1])
        w.writerow(["a", 2, .8, "13.0", 5.3, 0, 1, 1, 1])   # wrong hemisphere
    monkeypatch.setattr(sys, "argv", ["x", "--candidate-root", str(tmp_path / "root"), "--signal-input", str(tmp_path / "sig.json"),
                                      "--model-dir", str(tmp_path / "model"), "--out", str(tmp_path / "o.json")])
    ebt.main()
    t = json.loads((tmp_path / "o.json").read_text())["samples"]["m"]["templates"]
    assert [t[f][r]["total"] for f in ("e", "mu") for r in ("pass", "neutral_tag")] == [0, 1, 0, 0]
