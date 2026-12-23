import json

import pytest

import gg_zbb_paired_gate as gate

HEADER = "event_id,candidate_slot,mass_gev,score,veto_pass,component\n"


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def run(tmp_path, roster, ref, alt, *extra):
    out = tmp_path / "out.json"
    gate.main(["--roster", write(tmp_path, "roster.csv", roster),
               "--reference", write(tmp_path, "ref.csv", ref),
               "--alternative", write(tmp_path, "alt.csv", alt),
               "--output", str(out), *extra])
    return json.loads(out.read_text())


def test_paired_retention_denominator_and_components(tmp_path):
    roster = "event_id\ne0\ne1\ne2\ne3\ne4\n"  # e4 has no candidate in either arm
    ref = HEADER + (
        "e0,0,5.30,0.9999,1,signal\n"
        "e0,1,5.30,0.9999,0,\n"            # second candidate, vetoed, default component
        "e1,0,5.20,0.9999,0,B0_Kgamma\n"   # removed by veto in reference only
        "e2,0,5.30,0.9990,1,signal\n"      # below BDT cut
        "e3,0,5.50,0.9999,1,signal\n")     # outside window
    alt = HEADER + (
        "e0,0,5.30,0.9999,1,signal\n"
        "e1,0,5.20,0.9999,1,B0_Kgamma\n"
        "e3,0,5.179,0.99951,1,signal\n"    # window edge is inclusive
        "e3,1,5.30,0.9995,1,signal\n")     # score cut is exclusive
    r = run(tmp_path, roster, ref, alt)
    assert r["generated_events"] == 5
    assert r["arms"]["reference"]["candidates_pre_veto"] == 3
    assert r["arms"]["reference"]["candidates_post_veto"] == 1
    assert r["arms"]["reference"]["events_pre_veto"]["k"] == 2
    assert r["arms"]["reference"]["events_post_veto"]["k"] == 1
    assert r["arms"]["reference"]["components"]["continuum"]["candidates_pre_veto"] == 1
    assert r["arms"]["reference"]["components"]["B0_Kgamma"]["events_post_veto"] == 0
    post = r["paired"]["post"]
    assert post["table"] == {"both": 1, "reference_only": 0, "alternative_only": 2, "neither": 2}
    assert post["mcnemar_exact"]["p_two_sided"] == pytest.approx(0.5)
    assert r["paired"]["pre"]["table"] == {"both": 2, "reference_only": 0, "alternative_only": 1, "neither": 2}


def test_zero_count_has_nonzero_exact_upper_limit():
    f = gate.fraction(0, 153)
    assert f["fraction"] == 0
    assert f["upper90_one_sided"] == pytest.approx(1 - 0.1 ** (1 / 153))
    assert gate.fraction(5, 5)["upper90_one_sided"] == 1.0


def test_no_discordant_pairs_gives_unit_mcnemar_and_empty_conditional(tmp_path):
    r = run(tmp_path, "event_id\ne0\ne1\n", HEADER, HEADER)
    post = r["paired"]["post"]
    assert post["mcnemar_exact"]["p_two_sided"] == 1.0
    assert post["loss_given_reference_selected"]["fraction"] is None
    assert r["arms"]["reference"]["veto_event_loss_given_pre_veto"]["fraction"] is None


@pytest.mark.parametrize("candidates,message", [
    ("e0,0,5.3,0.9999,1,\ne0,0,5.3,0.9999,1,\n", "duplicate candidate key"),
    ("zz,0,5.3,0.9999,1,\n", "not in the roster"),
    ("e0,0,5.3,0.9999,2,\n", "veto_pass must be 0 or 1"),
    ("e0,0,nan,0.9999,1,\n", "not finite"),
    ("e0,x,5.3,0.9999,1,\n", "candidate_slot"),
])
def test_invalid_candidate_rows_fail(tmp_path, candidates, message):
    with pytest.raises(ValueError, match=message):
        run(tmp_path, "event_id\ne0\n", HEADER + candidates, HEADER)


def test_same_slot_in_different_events_is_valid_and_duplicate_roster_fails(tmp_path):
    r = run(tmp_path, "event_id\ne0\ne1\n",
            HEADER + "e0,0,5.3,0.9999,1,\ne1,0,5.3,0.9999,1,\n", HEADER)
    assert r["arms"]["reference"]["events_post_veto"]["k"] == 2
    with pytest.raises(ValueError, match="duplicate roster event_id"):
        run(tmp_path, "event_id\ne0\ne0\n", HEADER, HEADER)


def test_event_ids_are_matched_exactly(tmp_path):
    with pytest.raises(ValueError, match="not in the roster"):
        run(tmp_path, "event_id\ne0\n", HEADER + "e0 ,0,5.3,0.9999,1,\n", HEADER)


def test_strata_require_complete_weights_and_skip_pooled_exact_when_unequal(tmp_path):
    roster = "event_id,stratum\ne0,a\ne1,b\n"
    ref = HEADER + "e0,0,5.3,0.9999,1,\n"
    alt = HEADER + "e1,0,5.3,0.9999,1,\n"
    with pytest.raises(ValueError, match="exactly the roster strata"):
        run(tmp_path, roster, ref, alt, "--stratum-weight", "a=1")
    r = run(tmp_path, roster, ref, alt, "--stratum-weight", "a=1", "--stratum-weight", "b=3")
    assert r["paired"] is None
    assert r["paired_by_stratum"]["a"]["post"]["table"]["reference_only"] == 1
    assert r["weighted_paired_tables"]["post"] == {
        "both": 0.0, "reference_only": 1.0, "alternative_only": 3.0, "neither": 0.0}
    r = run(tmp_path, roster, ref, alt, "--stratum-weight", "a=2", "--stratum-weight", "b=2")
    assert r["paired"]["post"]["table"]["alternative_only"] == 1


def test_weights_without_stratum_column_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="no stratum column"):
        run(tmp_path, "event_id\ne0\n", HEADER, HEADER, "--stratum-weight", "a=1")
