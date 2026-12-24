import numpy as np
import pytest

from kstar_programme_baseline import two_windows
from kstar_vertex_energy import fit_energy
from radiative_central_truth_audit import FIELDS, audit


def test_no_peak_overlap_matches_independent_poisson_ratio():
    result = two_windows([[0.8, 0], [0, 0.5]], 100, 0.01)
    assert result["relative_ratio_stat_times_sqrt_presel_bs_count"] == pytest.approx(np.sqrt(1 / 80 + 1 / 0.5))
    assert result["absolute_bd_leakage_error_for_target"] == pytest.approx(0.00005)


def test_tail_variation_recovers_finite_difference():
    r = np.array([[0.6, 0.15], [0.2, 0.5]])
    true_yields = [90, 1]
    mu = r @ true_yields
    epsilon = 1e-8
    perturbed = r.copy()
    perturbed[1, 0] += epsilon
    nd, ns = np.linalg.solve(perturbed, mu)
    derivative = (np.log(ns / nd) - np.log(1 / 90)) / epsilon
    result = two_windows(r, 90, 0.01)
    assert result["d_log_ratio_d_bd_leakage"] == pytest.approx(derivative, rel=1e-5)
    assert result["bd_over_bs_in_bs_window"] == pytest.approx(36)
    assert np.array(result["yield_covariance_bd_bs_per_presel_bs_candidate"])[0, 1] < 0


def test_unidentifiable_peak_fit_is_not_a_sensitivity():
    with pytest.raises(np.linalg.LinAlgError):
        two_windows([[0.4, 0.4], [0.4, 0.4]], 90, 0.01)


def test_vertex_constraint_flags_misalignment_and_wrong_sign():
    cov = np.diag([0.01, 0.01])
    good = fit_energy([-2, 0], [0.5, 0], cov)
    assert (good.energy, good.sigma, good.chi2, good.ndof) == pytest.approx((4, 0.2, 0, 1))
    wrong = fit_energy([2, 0.5], [0.5, 0], cov)
    assert (wrong.energy, wrong.chi2) == pytest.approx((-4, 25))


def test_vertex_constraint_collinear_and_nearly_collinear():
    cov = np.diag([1., 1.])
    assert fit_energy([0, 0], [0, 0], cov) is None
    almost = fit_energy([-4e-6, 0], [1e-6, 0], cov)
    assert (almost.energy, almost.sigma) == pytest.approx((4, 1e6))
    combined = fit_energy([0, 0], [0, 0], np.diag([1., 1., 0.04]), ecal_energy=6)
    assert (combined.energy, combined.sigma) == pytest.approx((6, 0.2))


def test_vertex_constraint_uses_full_covariance():
    # Covariance with positive xy correlation: at fixed y residual, x shifts.
    constrained = fit_energy([-2., -1.], [0.5, 0.], [[1., 0.5], [0.5, 1.]])
    assert constrained.energy == pytest.approx(3)
    assert constrained.sigma == pytest.approx(np.sqrt(3))
    assert constrained.chi2 == pytest.approx(1)
    combined = fit_energy([-2., 0], [0.5, 0], np.diag([0.01, 0.01, 0.04]), ecal_energy=6.)
    assert (combined.energy, combined.sigma) == pytest.approx((5, 0.2 / np.sqrt(2)))


def test_central_audit_keeps_decay_chain_and_signed_topology():
    # B mixes to anti-B; anti-B -> K* gamma; pi0 -> gamma gamma. Only decaying B counted.
    arrays = [[511, -511, 313, 22, 111, 22, 22], [0, 0, 1, 2, 3, 3, 4],
              [0, 1, 2, 3, 3, 4, 5], [0, 1, 1, 4, 4],
              [0, 1, 3, 3, 3, 5, 5], [1, 3, 3, 3, 5, 5, 5], [1, 2, 3, 5, 6]]
    result = audit(dict(zip(FIELDS, ([x] for x in arrays), strict=True)))
    assert result["terminal_b_hadrons"] == {"-511": 1}
    assert result["direct_b_gamma_topologies"] == {"-511 -> 22 313": 1}
    assert result["final_photons_by_direct_parent"] == {"511": 1, "111": 2}


def test_truth_production_index_collapses_both_signed_and_unsigned_copies():
    from kstar_vertex_truth_closure import production_index

    # A B* feeds the weakly decaying B; this is the beginning of the B flight.
    assert production_index(3, 511, [513, 511, 511, -511],
                            [0, 0, 1, 2], [0, 1, 2, 3], [0, 1, 2]) == 1
