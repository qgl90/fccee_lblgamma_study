"""Edge cases of the all-flavour BF/lambda ratio projection."""
import math

import pytest

from gg_flavour_ratio import FRAG_RATIO, row


def _reach(z_b0):
    return {
        "designs": {
            "d": {
                "best_cut_B0": 0.9,
                "cuts": {
                    "0.9": {
                        "pi0_0p2_eta_1p0": {
                            "Z_B0": z_b0,
                            "Z_Bs": 30.0,
                            "rel_prec": {"B0": 0.16, "Bs": 0.026},
                            "ul_bf_B0": 4.2e-9,
                            "sigma_log_ratio": 0.18,
                            "yields": {"B0": 6000.0, "Bs": 34000.0, "zbb": 500000.0, "pi0pi0": 100000.0},
                        }
                    }
                },
            }
        }
    }


@pytest.mark.parametrize("z,regime", [(5.0, "precision"), (4.99, "evidence"), (2.9, "limit")])
def test_measurement_regime_boundary(z, regime):
    out = row(_reach(z), "d")
    assert out["measurement_regime"] == regime


def test_external_fragmentation_is_added_in_quadrature():
    out = row(_reach(6.0), "d")
    expected_r = math.hypot(0.18, FRAG_RATIO)
    assert out["sigma_R_over_R_stat"] == pytest.approx(0.18)
    assert out["sigma_R_over_R_total"] == pytest.approx(expected_r)
    assert out["sigma_r_lambda_over_r_lambda_total"] == pytest.approx(0.5 * expected_r)
    assert out["sigma_r_lambda_over_r_lambda_fragmentation"] == pytest.approx(0.5 * FRAG_RATIO)
