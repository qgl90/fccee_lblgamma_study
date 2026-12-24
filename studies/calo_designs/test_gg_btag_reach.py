from types import SimpleNamespace

import pytest

from gg_btag_reach import read_point, scaled_point


def test_zero_tag_survivor_uses_three_over_rows():
    d = {"by_design_cut": {"d": {"0.9999": {
        "background": {fl: {"eff_other": {"0.5": 0.0}, "rows_before": 100} for fl in ("zbb", "zcc", "zss", "zud")},
        "signal": {s: {"eff": {"0.5": 0.9}} for s in ("bd2gammagamma", "bs2gammagamma")},
        "pi0pi0": {"eff_other": {"0.5": 0.95}}}}}}
    bg, used, sig, pi0 = read_point(d, "d", 0.9999, 0.5)
    assert bg["zud"] == 0.0
    assert used["zud"] == pytest.approx(0.03)
    assert sig["bd2gammagamma"] == pytest.approx(0.9)
    assert pi0 == pytest.approx(0.95)


def test_scaled_point_scales_every_yield_and_resets_total():
    point = SimpleNamespace(
        z={fl: {"expected": 100.0, "raw": 10} for fl in ("zbb", "zcc", "zss", "zud")},
        z_total=400.0, z_raw_total=40, z_mc_limited=True,
        signal={s: {"yield": 50.0, "eff": 0.5} for s in ("bd2gammagamma", "bs2gammagamma")},
        pi0pi0={"yield": 20.0})
    bg = {"zbb": 0.9, "zcc": 0.2, "zss": 0.1, "zud": 0.05}
    sig = {"bd2gammagamma": 0.8, "bs2gammagamma": 0.7}
    q = scaled_point(point, bg, sig, 0.6)
    assert q.z["zbb"]["expected"] == pytest.approx(90.0)
    assert q.z["zud"]["expected"] == pytest.approx(5.0)
    assert q.z_total == pytest.approx(125.0)
    assert q.signal["bd2gammagamma"]["yield"] == pytest.approx(40.0)
    assert q.pi0pi0["yield"] == pytest.approx(12.0)
    assert q.z_mc_limited is False
    # The input point is not mutated.
    assert point.z["zbb"]["expected"] == 100.0
