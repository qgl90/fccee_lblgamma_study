import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "docs/data/gg_toy_fit_20261212.json"
FIGS = ROOT / "studies/calo_designs/figures"


@pytest.fixture(scope="module")
def toy():
    if not DATA.exists():
        pytest.skip("run gg_toy_fit.py first")
    return json.loads(DATA.read_text())


def test_asimov_closes_to_frozen_fit(toy):
    a = toy["asimov"]
    assert a["fit"]["Z_B0"] == pytest.approx(5.892415943132904, abs=1e-9)
    assert a["fit"]["Z_Bs"] == pytest.approx(31.599592538833022, abs=1e-9)
    assert a["limit_B0_b0_absent"]["limit_bf"] == pytest.approx(4.493695529708301e-9, rel=1e-9)
    assert a["limit_B0_b0_absent"]["limit_events"] == pytest.approx(1438.2775509834478, rel=1e-9)


def test_toy_ensemble_summaries(toy):
    assert toy["n_toys_per_ensemble"] == 500
    sm = toy["sm_toys"]
    bkg = toy["background_only_toys"]
    assert sm["n"] == bkg["n"] == 500
    assert sm["Z_B0_median"] > sm["Z_B0_p16"] > 0
    assert sm["Z_B0_median"] < sm["Z_B0_p84"]
    assert bkg["n_good_limits"] == 500
    assert bkg["limit_bf_median"] > bkg["limit_bf_p16"] > 0
    assert bkg["limit_bf_median"] < bkg["limit_bf_p84"]
    assert toy["observed"]["sm_Z_B0"] > 0
    assert toy["observed"]["bkg_limit_bf"] > 0


def test_toy_has_fit_and_limit_selection(toy):
    sm = toy["sm_toy"]["fit"]
    bkg = toy["background_only_toy"]["fit"]
    assert sm["yields"]["B0"] > 0
    assert sm["yields"]["Bs"] > 0
    assert sm["chi2_over_dof"] == pytest.approx(1.0, abs=0.1)
    assert bkg["yields"]["B0"] >= 0
    assert bkg["limit_B0"]["limit_events"] > bkg["yields"]["B0"]


def test_toy_figures_exist():
    for name in ("gg_toy_sm_fit_20261212.png", "gg_toy_limit_fit_20261212.png",
                 "gg_toy_ensemble_20261212.png"):
        path = FIGS / name
        if not path.exists():
            pytest.skip("figures are generated with the toy run")
        assert path.stat().st_size > 10_000
