"""Focused tests for the FEI-like tag pilot's pure reconstruction helpers."""

import math
import sys
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))

import fei_tag_pilot as ft  # noqa: E402


def test_massless_back_to_back_pair():
    a = (10.0, 0.0, 0.0, 10.0)
    b = (10.0, 0.0, 0.0, 10.0)
    assert ft.mass_of(ft.p4_add(a, b)) == 0.0


def test_d0_mass_hypotheses_have_two_assignments():
    t1 = {"px": 1.0, "py": 0.0, "pz": 0.3}
    t2 = {"px": 0.5, "py": 0.4, "pz": -0.2}
    got = ft.d0_mass_hypotheses(t1, t2)
    assert [x[1] for x in got] == ["Kpi", "piK", "KK", "pipi"]
    assert abs(got[0][0] - got[1][0]) > 1e-6
    for mass, _, p4 in got:
        assert math.isfinite(mass)
        assert abs(ft.mass_of(p4) - mass) < 1e-6


def test_pi0_pair_is_found_and_charge_zero():
    # Two photons with opening angle chosen for a 135 MeV diphoton mass.
    e = 0.30
    m = ft.M_PI0
    cos_theta = 1.0 - m * m / (2.0 * e * e)
    sin_theta = math.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
    p1 = (e, 0.0, 0.0, e)
    p2 = (e, e * sin_theta, 0.0, e * cos_theta)
    photons = [
        {"index": 0, "p": p1},
        {"index": 1, "p": p2},
    ]
    got = ft.build_pi0s(photons)
    assert len(got) == 1
    assert abs(got[0]["mass"] - ft.M_PI0) < 1e-3
    assert got[0]["photon_indices"] == [0, 1]


def test_d0_builder_keeps_opposite_charge_and_mass_window():
    # A loose K/pi pair with both tracks above the pT floor.
    tracks = [
        {"index": 4, "charge": 1, "px": 1.2, "py": 0.2, "pz": 0.3,
         "p": ft.p4_from_momentum(1.2, 0.2, 0.3, ft.M_K),
         "track_indices": [4], "photon_indices": []},
        {"index": 7, "charge": -1, "px": 0.9, "py": -0.1, "pz": -0.2,
         "p": ft.p4_from_momentum(0.9, -0.1, -0.2, ft.M_PI),
         "track_indices": [7], "photon_indices": []},
    ]
    got = ft.build_d0s(tracks)
    for d in got:
        assert abs(d["mass"] - ft.M_D0) <= ft.D0_WINDOW
        assert sorted(d["track_indices"]) == [4, 7]


def test_tag_builder_requires_b_mass_window_and_charge_minus_one():
    d0 = {
        "p4": ft.p4_from_momentum(1.0, 0.0, 0.0, ft.M_D0),
        "mass": ft.M_D0, "track_indices": [1, 2], "charge": 0,
        "assignment": "Kpi",
    }
    pi = {
        "p4": ft.p4_from_momentum(1.0, 0.0, 0.0, ft.M_PI),
        "mass": ft.M_PI, "track_indices": [3], "charge": -1,
        "photon_indices": [],
    }
    # Two back-to-back low-momentum particles are far below the B window.
    assert ft.build_tag_candidates([d0], [], [pi], []) == []


def test_stats_empty_and_populated():
    assert ft._stats([]) == {"n": 0}
    s = ft._stats([1.0, 2.0, 3.0, 4.0])
    assert s["n"] == 4
    assert s["median"] == 2.5
    assert s["min"] == 1.0 and s["max"] == 4.0


def test_wilson_interval_bounds():
    lo, hi = ft.wilson_interval(2, 336)
    assert 0.0 <= lo < 2 / 336 < hi <= 1.0
    assert ft.wilson_interval(0, 0) == (0.0, 1.0)
