"""Design-table tests (pytest, no ROOT)."""
import json
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "analysis"))
from emulation import calo_container as calo  # noqa: E402

V3, V4 = "config/calo_designs_v3.json", "config/calo_designs_v4.json"


def test_tables_load():
    assert list(calo.load_table(V3)) == list(calo.load_table(V4))
    assert calo.load_table("config/calo_designs_card_closure.json").keys() == {"idea_upstream_card", "alfa_card"}


def test_v4_changes_only_the_documented_settings():
    changed = {"direction_reference", "efficiency", "ecal_min_significance", "seed"}
    keys = [k for k, _, _ in calo.FIELDS]
    for name, old in calo.load_table(V3).items():
        a, b = calo.resolve({**old, "seed": "event_entry"}), calo.resolve(calo.load(V4, name))
        assert {k for k, x, y in zip(keys, a, b) if x != y} == changed


@pytest.mark.parametrize("change", [
    {"angular_modle": 1}, {"merge_mode": "cartesian"}, {"merge_size": 0.}, {"efficiency": 1.1}, {"angular_model": 3},
    {"pointing_model": 3}, {"name": "has-dash"}, {"eta_max": -1.}, {"stochastic": float("nan")}, {"truth_pool": "none"},
    {"direction_reference": "origin"}, {"seed": 1}])
def test_bad_design_is_an_error(change):
    with pytest.raises(ValueError):
        calo.resolve({"name": "d", **change})


def test_unknown_design_and_duplicates(tmp_path):
    with pytest.raises(ValueError):
        calo.load(V4, "nope")
    table = tmp_path / "t.json"
    table.write_text(json.dumps({"designs": [{"name": "a"}, {"name": "a"}]}))
    with pytest.raises(ValueError):
        calo.load_table(table)


def test_struct_order_matches_header():
    header = (calo.INCLUDE_DIR / "calo_response.h").read_text()
    body = header.split("struct Design {")[1].split("};")[0]
    names = [n.strip() for line in body.splitlines() for part in [line.split("//")[0].strip().rstrip(";")] if part
             for n in part.split(None, 1)[1].split(",")]
    keys = [k.removesuffix("_gev").removesuffix("_mm") for k, _, _ in calo.FIELDS]
    keys[keys.index("seed")] = "content_seed"
    assert names == keys + ["tag"]
