"""Unit tests for the ancestry-aware truth classifier in BG-1."""

import numpy as np

from gg_background_decomposition import CLASSES, classify


def _one(p1, p2, m1=1, m2=1, g1=0, g2=0):
    return classify(np.array([p1]), np.array([p2]), np.array([m1]),
                    np.array([m2]), np.array([g1]), np.array([g2]))[0]


def test_b_feed_down_requires_b_ancestry():
    assert _one(111, 111, g1=511, g2=511) == "pi0pi0"
    assert _one(111, 221, g1=511, g2=531) == "pi0eta"
    assert _one(221, 221, g1=511, g2=531) == "etaeta"
    # A pi0 pair from a light-quark event is combinatorial, not B feed-down.
    assert _one(111, 111, g1=2, g2=2) == "light_combinatorial"


def test_unmatched_photon_is_not_a_feed_down():
    assert _one(111, 221, 0, 1, 511, 511) == "misid_or_unmatched"
    assert _one(511, 511, 1, 0) == "misid_or_unmatched"


def test_b_charm_and_direct_origins_are_separated():
    assert _one(511, 111, g1=0, g2=511) == "radiative_b_neutral"
    assert _one(511, 22) == "radiative_b_other"
    assert _one(511, 531) == "direct_bb"
    assert _one(111, 421, g1=421, g2=0) == "charm_neutral"
    assert _one(421, 411) == "charm_combinatorial"


def test_light_and_other_are_fallbacks():
    assert _one(2, 111, g1=0, g2=2) == "light_combinatorial"
    assert _one(2, 3) == "light_combinatorial"
    assert _one(999999, 999998) == "other"


def test_classifier_length_and_known_classes():
    out = classify(np.array([111, 111, 0]), np.array([111, 221, 0]),
                   np.array([1, 1, 0]), np.array([1, 1, 0]),
                   np.array([511, 511, 0]), np.array([511, 531, 0]))
    assert list(out) == ["pi0pi0", "pi0eta", "misid_or_unmatched"]
    assert set(out).issubset(set(CLASSES))
