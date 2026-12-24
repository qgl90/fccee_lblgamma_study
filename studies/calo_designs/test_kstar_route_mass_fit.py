import numpy as np
import pytest

from kstar_route_mass_fit import RouteSpectrum, partition, with_values, yields


PARAMS = (1800, .42, 280, 230, 80, -.005, .033, .067, 1.35, 1.6, 1.8, 2., 3.5, 2.6, -.7, 0.)


def spectrum():
    edges = np.linspace(5, 5.6, 31)
    phi = np.exp(-.5*((edges[:-1]+.01-5.19)/.028)**2)
    return RouteSpectrum(edges, phi/phi.sum())


def test_partition_uses_ranked_winner_and_never_splits_a_file():
    records = []
    for file in range(30):
        for e in range(2):
            records.append({"file": f"{file}.root", "central_entry": e, "event_entry": 100+e,
                            "slot": 0, "mass": 5.0 + file/100 + e/1000, "score": .95, "class": "other"})
    winner = {**records[0], "class": "signal", "score": .98, "slot": 1}
    records.append(winner)
    labels = [{"file": "0.root", "entry": 0, "event_entry": 100, "slot": 1, "route": "photon_first"}]
    a, b = partition(records, labels)
    assert not {round((m-5)*100) for m, _ in a} & {round((m-5)*100) for m, _ in b}
    assert len(a)+len(b) == 60
    assert (winner["mass"], "photon_first") in a+b
    with pytest.raises(ValueError, match="mismatched Bd route key"):
        partition(records, [{**labels[0], "slot": 0}])


def test_identical_route_shapes_have_no_mass_information_about_fraction():
    s = spectrum()
    equal = with_values(PARAMS, width_in=.033, alpha_low_in=1.35, alpha_high_in=1.6)
    p = s.shapes(equal)
    np.testing.assert_allclose(yields(with_values(equal, explicit_fraction=0)) @ p,
                               yields(with_values(equal, explicit_fraction=1)) @ p)


def test_controlled_floating_shape_fit_recovers_distinguishable_mixture():
    s = spectrum()
    p = s.shapes(PARAMS)
    data = yields(PARAMS) @ p
    controls = np.array([[3400.], [2800.]])*p[:2]
    f = s.fit(data, controls, starts=(with_values(PARAMS, explicit_fraction=.8, bs=50.,
                                                 alpha_high_ex=2.4, alpha_low_in=1.2),))
    assert f.values["bs"] == pytest.approx(280, abs=2)
    assert f.values["explicit_fraction"] == pytest.approx(.42, abs=.01)
    assert f.values["alpha_high_ex"] == pytest.approx(1.6, abs=.05)
    assert f.values["alpha_low_in"] == pytest.approx(1.8, abs=.05)
    assert s.fit(data, controls, constraints={"bs": 0}, starts=(tuple(f.values),)).fval-f.fval > 4
