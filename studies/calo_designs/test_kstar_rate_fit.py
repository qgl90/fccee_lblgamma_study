import numpy as np
import pytest

from kstar_bd_rate_audit import check_chain, winners
from kstar_mass_fit import Spectrum

def test_winner_ignores_truth_and_merges_physical_aliases():
    truth = {"file": "a", "central_entry": 4, "slot": 0, "score": 0.91, "class": "signal"}
    fake = {**truth, "file": "b", "slot": 1, "score": 0.96, "class": "fake"}
    tie = {**fake, "slot": 2, "class": "signal"}
    assert list(winners([truth, tie, fake], {"a": "input", "b": "input"}).values()) == [fake]


@pytest.mark.parametrize("sign", (-1, 1))
def test_exact_chain_checks_daughter_identity_but_not_reco_assignment(sign):
    pdg = np.array([511 * sign, 313 * sign, 22, 321 * sign, -211 * sign, 22])
    begin = [0, 2, 4, 4, 4, 4]
    end = [2, 4, 4, 4, 4, 4]
    daughters = [1, 2, 3, 4]
    assert check_chain(pdg, begin, end, daughters, 0, [4, 3], 2)
    assert not check_chain(pdg, begin, end, daughters, 0, [4, 3], 5)
    pdg[1] *= -1
    assert not check_chain(pdg, begin, end, daughters, 0, [4, 3], 2)
    pdg[3:5] *= -1
    assert check_chain(pdg, begin, end, daughters, 0, [4, 3], 2, decay_sign=-sign)


def test_nonzero_injection_fits_with_free_tails_and_backgrounds():
    edges = np.linspace(5, 5.6, 61)
    centers = (edges[:-1] + edges[1:]) / 2
    phi = np.exp(-0.5 * ((centers - 5.18) / 0.035)**2)
    parameters = (1600, 450, 350, 90, -0.006, 0.045, 1.35, 4.2, 1.5, 2.5, -0.45, 0.)
    model = Spectrum(edges, phi / phi.sum())
    data = model.components(parameters).sum(axis=0)
    result = model.fit(data)
    assert result.valid
    assert result.values["bs"] == pytest.approx(450, abs=1.5)
    assert result.values["phi"] == pytest.approx(90, abs=1.5)
    assert result.values["alpha_high"] == pytest.approx(1.5, abs=0.08)
    null = model.fit(data, fixed_bs=0, start=tuple(result.values))
    assert null.valid and 2 * (null.fval - result.fval) > 1
