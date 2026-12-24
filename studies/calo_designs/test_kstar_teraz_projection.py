import numpy as np
import pytest

from kstar_teraz_projection import TEST_LABELS, asimov, normalization, undetectable_leakage
from test_kstar_route_mass_fit import PARAMS, spectrum


def test_single_bd_rate_and_central_background_event_normalization():
    ref = {"published_fcc_benchmark": {"r_b": .2, "z_hadronic_bf": .5, "f_d": .4, "f_s": .1},
           "branching_fractions": {"bd_kstar_gamma": {"value": 4e-5}, "kstar0_charged_kpi": {"value": .5}},
           "rate_ratios": {"bs_to_bd_kpi_low": {"value": .04, "stat": [.01], "syst": [.003]}}}
    classes = {"Kstar_first": 100, "photon_first": 250, "other": 33, "phi_like": 4}
    order = {"generator_counts": [{"parent_pdg": pid, "order": r, "daughter_selection": "charged_Kpi", "count": c}
                                 for pid, r, c in ((511, "Kstar_first", 800), (-511, "photon_first", 1600))]}
    n = normalization(ref, {"input_events": 4*TEST_LABELS}, order,
                      {"archived_truth_winners_by_order": {**classes, "not_joined": 0}}, classes, 10**12, .75)
    assert n["bd_selected_once"] == pytest.approx(8e5)
    assert n["bd_exclusive_response_share"] == pytest.approx(8e5*100/350)
    assert n["bd_selected_once"] == pytest.approx(n["bd_exclusive_response_share"]+n["bd_inclusive_response_share"])
    assert n["bs_selected_proxy"] == pytest.approx(6e3)
    assert n["continuum_proxy"] == pytest.approx(1e11/TEST_LABELS*33)


def test_signal_like_redistribution_preserves_each_bin_in_a_signal_free_fit():
    d, s = np.array([.5, .3, .2]), np.array([.05, .6, .35])
    fraction, fake = undetectable_leakage(1.e6, 1.e4, d, s)
    assert fraction == pytest.approx(1/101)
    np.testing.assert_allclose(fake, 1.e6*d+1.e4*s, rtol=1e-14)
    assert undetectable_leakage(1.e6, 0., d, s)[0] == 0.


def test_free_route_fraction_never_strengthens_same_model_null_rejection():
    s = spectrum()
    p = np.asarray(PARAMS, dtype=float)
    controls = 3000*s.shapes(p)[:2]
    fixed = asimov(s, p, controls, fixed_fraction=True, curved=True, intervals=False)
    floated = asimov(s, p, controls, fixed_fraction=False, curved=True, intervals=False)
    assert .1 < floated["q0"] < fixed["q0"] + 1e-5
    frozen_response = asimov(s, p, controls, fixed_fraction=True, curved=True, intervals=False, fixed_response=True)
    assert frozen_response["q0"] >= fixed["q0"] - 1e-5
