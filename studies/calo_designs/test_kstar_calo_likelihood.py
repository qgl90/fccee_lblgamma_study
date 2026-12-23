import awkward as ak
import numpy as np
import pytest

from kstar_calo_likelihood import CaloSpectrum
from kstar_calo_selected_fit import fit as fit_selected
from kstar_calo_templates import winners
from kstar_calo_unbinned import ContinuousSpectrum
from kstar_teraz_projection import deviance_residual, undetectable_leakage
from train_kstar_calo_bdt import bdt_rejection, fom_row


def test_candidate_rank_preserves_slots_after_mass_rejection():
    mass = ak.Array([[4.9, 5.26, 5.28], [], [5., 5.6], [5.28, 5.28]])
    kpi = ak.Array([[.89555, .9, .94], [], [.89, .89], [.9, .9]])
    assert ak.to_list(mass[winners(mass, kpi, 5., 5.6)]) == [[5.26], [], [], [5.28]]
    assert ak.to_list(mass[winners(mass, kpi, 5., 5.6, kpi_half_window=.002)]) == [[], [], [], []]


def spectrum():
    u = np.linspace(-1, 1, 21)
    p = np.array([np.exp(-((u-m)/w)**2) + .02 for m, w in ((-.15, .25), (.3, .27))])
    p /= p.sum(axis=1, keepdims=True)
    phi = np.exp(-((u+.45)/.25)**2)
    return CaloSpectrum(p * np.array([[400.], [200.]]), [20000., 500., 6000., 1000.],
                        np.ones(len(u))/len(u), phi/phi.sum(), u)


def test_profiled_mc_cannot_exclude_exact_shape_alias_more_than_auxiliary():
    model = spectrum()
    nd, ns = model.yields[:2]
    _, alias = undetectable_leakage(nd, ns, *model.signal)
    ctrl = deviance_residual(model.counts[0], model.mc[0]*alias/(nd+ns))
    fixed = model.conditional_deviance(0., False)
    floating = model.conditional_deviance(0., True)
    assert 0 < floating < min(fixed, ctrl @ ctrl)
    assert model.sensitivity(float_shapes=True)["bs_profile_delta_1"][0] == 0.


@pytest.mark.parametrize("floating", [False, True])
def test_profile_curvature_agrees_with_joint_bd_bs_covariance(floating):
    model = spectrum()
    cov = model.covariance(floating)
    shift = .005 * np.sqrt(cov[1, 1])
    q = model.conditional_deviance(model.yields[1] + shift, floating)
    assert q == pytest.approx(.005**2, rel=.003)
    assert np.linalg.eigvalsh(cov).min() > 0.
    if floating:
        assert cov[1, 1] > model.covariance(False)[1, 1]


def test_unbinned_profile_retains_the_signal_like_tail_null():
    u, w = np.polynomial.legendre.leggauss(96)
    p = np.array([np.exp(-((u-m)/s)**2)+.02 for m, s in ((-.2,.27),(.2,.23),(-.45,.3),(-.55,.25))])
    m = ContinuousSpectrum(u, w, p, np.array([6000., 100., 4000., 200.]), np.array([500.,400.]), .25)
    fixed = m.sensitivity(False)
    floating = m.sensitivity(True)
    assert fixed["q0"] > floating["q0"] > 0
    x = np.zeros(m.problem(True)[1])
    x[0] = m.y[1]/m.y[0]
    x[1] = -1.
    x[6] = m.y[1]/sum(m.y[:2])/m.alias_scale
    res = m.problem(True)[0](x, False)
    np.testing.assert_allclose(res[:len(u)], 0., atol=1e-10)
    assert floating["q0"] <= res @ res


def test_selected_sparse_continuous_fit_and_missing_peaking_background(tmp_path):
    rng = np.random.default_rng(14)
    for mode, mean, weight, count in (("bs", 5.367, 1, 300), ("bd", 5.28, 80, 500), ("zbb", 5.25, 125, 580)):
        mass = np.clip(rng.normal(mean, .05, count), 5.001, 5.599)
        phi = np.arange(count) % 8 == 0 if mode == "zbb" else np.zeros(count, dtype=bool)
        np.savez_compressed(tmp_path/f"nominal_{mode}_test.npz", mass_gev=mass, event_weight=weight, phi_like=phi)
    selection = {"cut": .9, "test": {"bd_selected_over_input": .5, "bs_selected_over_input": .6}}
    out = fit_selected("nominal", tmp_path, selection, 4.)
    assert out["conditional_bf_ratio_input"] == pytest.approx((300/40000)*4*.5/.6)
    assert out["floating_shapes_with_mc_only"]["q0"] < out["fixed_shapes"]["q0"]
    np.savez_compressed(tmp_path/"nominal_zbb_test.npz", mass_gev=mass, event_weight=weight, phi_like=np.zeros_like(phi))
    with pytest.raises(ValueError, match="insufficient held-out shape information"):
        fit_selected("nominal", tmp_path, selection, 4.)


def test_validation_fom_does_not_prefer_one_background_event_to_zero():
    denom = np.array([1000, 1000, 1000])
    generated = [100, 200, 10_000]
    zero = fom_row([200, 10, 0], denom, generated)
    one = fom_row([200, 10, 1], denom, generated)
    assert zero["background_zbb_poisson_95pct_upper"] == pytest.approx(-10*np.log(.05))
    assert zero["fom"] == pytest.approx(20/np.sqrt(22))
    assert zero["fom"] > zero["fom_with_zbb_95pct_upper"] > one["fom_with_zbb_95pct_upper"]


def test_bdt_rejection_reports_finite_bounds_for_zero_survivors():
    row = bdt_rejection(0, 100, 5.)
    assert row["pass_fraction"] == 0.
    assert row["rejection_factor"] is None
    assert row["rejection_factor_95pct_lower"] == pytest.approx(1/(1-.05**.01))
    assert row["poisson_95pct_upper"] == pytest.approx(-5*np.log(.05))
    assert bdt_rejection(0, 0, 5.)["rejection_factor_95pct_lower"] is None
    assert bdt_rejection(5, 5, 5.)["rejection_factor_95pct_lower"] == 1.
    assert bdt_rejection(5, 100, 5.)["rejection_factor"] == 20.
