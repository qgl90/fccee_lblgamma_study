import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from global_lcda_fit import LAMBDA0, neutral_covariance, solve, summarize


def test_neutral_covariance_is_positive_and_has_theory_floor():
    point = {'B0_rel_precision': 0.05, 'Bs_rel_precision': 0.02,
             'sigma_log_ratio_stat': 0.06}
    cov = neutral_covariance(point, 0.05)
    assert np.allclose(cov, cov.T)
    assert np.all(np.linalg.eigvalsh(cov) > 0)
    ratio_var = cov[0, 0] + cov[1, 1] - 2.0 * cov[0, 1]
    assert np.isclose(ratio_var, 0.06 ** 2 + 0.05 ** 2)


def test_linear_fit_recovers_a_known_point():
    A = np.eye(3)
    y = np.array([0.2, -0.1, 0.3])
    C = np.diag([0.1 ** 2, 0.2 ** 2, 0.3 ** 2])
    params, cov, chi2 = solve(A, y, C)
    assert np.allclose(params, y)
    assert np.isclose(chi2, 0.0)
    assert np.allclose(cov, C)


def test_summary_ratio_error_and_nuisance_outputs():
    params = np.array([0.1, -0.2, 0.05, 0.01, 0.02, -0.01])
    cov = np.diag([0.01, 0.02, 0.03, 0.004, 0.005, 0.006]) ** 2
    total = summarize(params, cov)
    assert np.isclose(total['lambda_Bu_gev'], LAMBDA0 * np.exp(0.1))
    assert np.isclose(total['lambda_Bd_over_Bs'], np.exp(-0.25))
    assert np.isclose(total['f_B_gev'], 0.1900 * np.exp(0.01))
    assert total['lambda_Bd_over_Bs_rel'] > 0.0
    assert len(total['correlations']) == 6
