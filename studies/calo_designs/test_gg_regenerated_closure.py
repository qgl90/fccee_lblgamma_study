import pytest

from gg_regenerated_closure import compare, paired_bootstrap, paired_entries


def test_pairing_reorders_shared_records_without_pairing_same_seed_entries():
    assert paired_entries([b"a", b"b", b"c"], [b"d", b"c", b"a"]) == {0: 2, 2: 1}


def test_duplicate_generated_record_cannot_establish_identity():
    with pytest.raises(ValueError, match="ambiguous generated-event fingerprint"):
        paired_entries([b"b"], [b"b", b"b"])


def test_common_mass_comparison_requires_same_parent_and_valid_emulation():
    original = ({0, 1, 2}, {
        (0, 40, 531): (5.300, 5.350),
        (1, 70, -531): (5.380, -999.0),
        (2, 60, -531): (5.270, 5.260),
    }, 7)
    alternative = ({3, 4, 5}, {
        (4, 40, 531): (5.370, None),
        (5, 70, -531): (5.360, None),
        (3, 91, -531): (5.360, None),
    }, 5)
    result = compare(original, alternative, {0: 4, 1: 5, 2: 3})
    assert result["candidate_event_cutflow"]["both_truth_matched_same_parent_candidates"] == 2
    assert result["candidate_event_cutflow"]["valid_crystal_candidates"] == 1
    assert result["mass_on_common_candidates"]["emulated_minus_regenerated"]["median_mev"] == pytest.approx(-20)


def test_no_paired_events_has_no_mass_estimate():
    result = compare((set(), {}, 0), (set(), {}, 0), {})
    assert result["mass_on_common_candidates"]["regenerated_upstream_idea"]["median_mev"] is None
    assert result["paired_bootstrap"] is None


def test_event_bootstrap_preserves_paired_translation_in_each_draw():
    a = [5.2, 5.25, 5.27, 5.4, 5.42]
    b = [m + 0.01 for m in a]
    result = paired_bootstrap([0, 0, 2, 3, 7], a, b, draws=50)
    assert result["events"] == 4
    assert result["crystal_minus_regenerated_half68_mev_ci95"] == pytest.approx([0.0, 0.0])
