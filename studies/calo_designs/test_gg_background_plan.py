"""Focused tests for the background-plan inventory state machine."""

import gg_background_plan as plan


def test_missing_stage0_wins_even_with_a_stage1_directory():
    assert plan._status("bs2pi0pi0", {"files": 0}, {"files": 0, "has_mva": False}, 100) == "missing_stage0"


def test_complete_stage1_without_mva_is_flagged():
    assert plan._status("bd2pi0pi0", {"files": 100}, {"files": 100, "has_mva": False}, 100) == "stage1_no_mva"


def test_partial_stage1_is_not_ready():
    assert plan._status("bd2pi0pi0", {"files": 100}, {"files": 84, "has_mva": False}, 100) == "partial_stage1"


def test_external_stage0_partial_stage1_is_not_ready():
    assert plan._status("bs2gammagamma", {"files": 0}, {"files": 84, "has_mva": False}, 100) == "partial_stage1"


def test_external_complete_without_mva_is_flagged_external():
    assert plan._status("bs2gammagamma", {"files": 0}, {"files": 100, "has_mva": False}, 100) == "signal_external_stage0"


def test_mva_complete_is_ready():
    assert plan._status("bd2gammagamma", {"files": 100}, {"files": 100, "has_mva": True}, 100) == "ready"


def test_priority_order_covers_every_work_package_once():
    ids = [p["id"] for p in plan.WORK_PACKAGES]
    assert len(plan.PRIORITY_ORDER) == len(set(plan.PRIORITY_ORDER))
    assert set(plan.PRIORITY_ORDER) == set(ids)
