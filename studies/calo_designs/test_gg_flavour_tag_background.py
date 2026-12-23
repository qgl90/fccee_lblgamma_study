import pytest

from gg_flavour_tag_background import _weights


def test_weights_have_separate_zbb_slice_and_zqq_entries():
    frozen = {"inputs": {
        "zbb_weight_per_candidate": 10.0,
        "zqq_weight_per_candidate": {"zcc": 20.0, "zss": 30.0, "zud": 40.0}}}
    w = _weights(frozen)
    assert w["zbb_slice"] == pytest.approx(40.0)
    assert w["zbb_soft"] == pytest.approx(10.0)
    assert w["zcc"] == pytest.approx(20.0)
    assert w["zud"] == pytest.approx(40.0)
