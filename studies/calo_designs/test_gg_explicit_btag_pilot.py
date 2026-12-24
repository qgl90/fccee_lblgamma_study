import pytest

from gg_explicit_btag_pilot import threshold_counts


def test_strict_opposite_tag_keeps_no_events_at_threshold():
    counts = threshold_counts([(0.50, 0.90), (0.45, 0.01), (0.01, 0.80)])
    assert counts["gg_ft_B_other"] == [2, 0, 0]
    assert counts["gg_ft_B_associated"] == [2, 2, 1]


def test_missing_scores_do_not_count_as_rejection():
    with pytest.raises(ValueError, match="unavailable b-tag scores"):
        threshold_counts([(0.80, 0.01), (-999.0, 0.60)])
