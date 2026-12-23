#!/usr/bin/env python3
"""Paired evaluation/statistical readiness gate for the audited Zbb B -> gamma gamma window.

Consumes two candidate tables (reference and alternative arm) produced from the *same*
generated passage plus the generated-event roster that fixes the denominator.  The
observable selection (BDT score and mass window, candidate-level observable veto) is
applied as given; nothing is tuned, and truth labels are used only as diagnostic
component labels.
"""
import argparse
import csv
import json
import math
from pathlib import Path

from scipy import stats

SCORE_MIN = 0.9995
MASS_WINDOW_GEV = (5.179, 5.467)
CONFIDENCE = 0.90
DEFAULT_COMPONENT = "continuum"

EPILOG = """\
input columns (CSV with header; extra columns are ignored; matching is exact, no
normalisation of event_id):
  roster          event_id [, stratum]
                  Every generated event exactly once, including events with no
                  candidate.  This fixes all denominators.  'stratum' (optional) names
                  the sample the event came from and requires --stratum-weight for
                  every stratum present.
  reference and   event_id, candidate_slot, mass_gev, score, veto_pass [, component]
  alternative     event_id        immutable generated-event key; must be in the roster
                                  (same generated passage in both arms)
                  candidate_slot  non-negative integer; (event_id, candidate_slot) must
                                  be unique within a file
                  mass_gev        candidate mass in GeV
                  score           frozen BDT score
                  veto_pass       observable veto outcome, 1 = candidate kept, 0 = vetoed
                  component       diagnostic label (e.g. signal, B0_Kgamma, B0_pi0pi0);
                                  missing column or empty cell = '%s'.  Never used for
                                  selection.
selection:
  pre-veto candidate   score > --score-min and --mass-min <= mass_gev <= --mass-max
  post-veto candidate  pre-veto candidate with veto_pass == 1
  an event is selected if it has at least one such candidate.
statistics:
  every fraction k/n carries an exact (Clopper-Pearson) one-sided 90%% upper limit,
  which is non-zero for k = 0 (1 - 0.1**(1/n)).  The McNemar test is exact (binomial on
  the discordant pairs, two-sided).  Pooled exact diagnostics are emitted only when all
  events carry the same weight; otherwise they are reported per stratum.
""" % DEFAULT_COMPONENT


def read_table(path, required):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        header = reader.fieldnames or []
        if len(set(header)) != len(header):
            raise ValueError(f"{path}: duplicate column names")
        missing = [name for name in required if name not in header]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        rows = []
        for number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{number}: wrong number of fields")
            rows.append((number, row))
    return rows


def finite(path, number, name, text):
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"{path}:{number}: {name} is not a number: {text!r}") from None
    if not math.isfinite(value):
        raise ValueError(f"{path}:{number}: {name} is not finite: {text!r}")
    return value


def load_roster(path, stratum_weights=None):
    """Return ({event_id: weight}, {event_id: stratum or None})."""
    rows = read_table(path, ("event_id",))
    if not rows:
        raise ValueError(f"{path}: empty roster")
    has_stratum = "stratum" in rows[0][1]
    strata, seen = {}, set()
    for number, row in rows:
        event = row["event_id"]
        if not event:
            raise ValueError(f"{path}:{number}: empty event_id")
        if event in seen:
            raise ValueError(f"{path}:{number}: duplicate roster event_id {event!r}")
        seen.add(event)
        if has_stratum:
            if not row["stratum"]:
                raise ValueError(f"{path}:{number}: empty stratum")
            strata[event] = row["stratum"]
    weights = {}
    if has_stratum:
        present = set(strata.values())
        given = stratum_weights or {}
        if present != set(given):
            raise ValueError(
                f"--stratum-weight must name exactly the roster strata {sorted(present)}; got {sorted(given)}")
        weights = {event: given[stratum] for event, stratum in strata.items()}
    else:
        if stratum_weights:
            raise ValueError("--stratum-weight given but the roster has no stratum column")
        weights = {event: 1.0 for event in seen}
        strata = {event: None for event in seen}
    return weights, strata


def load_candidates(path, roster):
    """Validated candidate rows: (event_id, slot, mass, score, veto_pass, component)."""
    rows = read_table(path, ("event_id", "candidate_slot", "mass_gev", "score", "veto_pass"))
    keys, out = set(), []
    for number, row in rows:
        event = row["event_id"]
        if event not in roster:
            raise ValueError(f"{path}:{number}: event_id {event!r} is not in the roster")
        try:
            slot = int(row["candidate_slot"])
        except ValueError:
            raise ValueError(f"{path}:{number}: candidate_slot is not an integer") from None
        if slot < 0:
            raise ValueError(f"{path}:{number}: negative candidate_slot")
        if (event, slot) in keys:
            raise ValueError(f"{path}:{number}: duplicate candidate key ({event!r}, {slot})")
        keys.add((event, slot))
        if row["veto_pass"] not in ("0", "1"):
            raise ValueError(f"{path}:{number}: veto_pass must be 0 or 1, got {row['veto_pass']!r}")
        out.append((
            event, slot,
            finite(path, number, "mass_gev", row["mass_gev"]),
            finite(path, number, "score", row["score"]),
            row["veto_pass"] == "1",
            row.get("component") or DEFAULT_COMPONENT,
        ))
    return out


def select(candidates, score_min, mass_window):
    """Apply the observable selection; return per-arm counts and selected event sets."""
    lo, hi = mass_window
    arm = {"candidates_pre": 0, "candidates_post": 0, "pre": set(), "post": set(), "components": {}}
    for event, _slot, mass, score, veto_pass, component in candidates:
        if not (score > score_min and lo <= mass <= hi):
            continue
        comp = arm["components"].setdefault(
            component, {"candidates_pre": 0, "candidates_post": 0, "pre": set(), "post": set()})
        for target in (arm, comp):
            target["candidates_pre"] += 1
            target["pre"].add(event)
            if veto_pass:
                target["candidates_post"] += 1
                target["post"].add(event)
    return arm


def fraction(k, n):
    """k of n with the exact one-sided 90% upper limit (non-zero for k = 0)."""
    if n <= 0:
        return {"k": k, "n": n, "fraction": None, "upper90_one_sided": None}
    upper = 1.0 if k >= n else float(stats.beta.ppf(CONFIDENCE, k + 1, n - k))
    return {"k": k, "n": n, "fraction": k / n, "upper90_one_sided": upper}


def arm_report(arm, generated):
    return {
        "candidates_pre_veto": arm["candidates_pre"],
        "candidates_post_veto": arm["candidates_post"],
        "events_pre_veto": fraction(len(arm["pre"]), generated),
        "events_post_veto": fraction(len(arm["post"]), generated),
        "veto_event_loss_given_pre_veto": fraction(len(arm["pre"] - arm["post"]), len(arm["pre"])),
        "components": {
            name: {
                "candidates_pre_veto": comp["candidates_pre"],
                "candidates_post_veto": comp["candidates_post"],
                "events_pre_veto": len(comp["pre"]),
                "events_post_veto": len(comp["post"]),
            } for name, comp in sorted(arm["components"].items())
        },
    }


def paired_stage(universe, ref, alt):
    """2x2 retention table with exact McNemar and conditional losses for one stage."""
    both = len(ref & alt & universe)
    ref_only = len((ref - alt) & universe)
    alt_only = len((alt - ref) & universe)
    n = len(universe)
    discordant = ref_only + alt_only
    p_value = 1.0 if discordant == 0 else float(stats.binomtest(ref_only, discordant, 0.5).pvalue)
    return {
        "generated_events": n,
        "table": {"both": both, "reference_only": ref_only, "alternative_only": alt_only,
                  "neither": n - both - ref_only - alt_only},
        "reference_only_fraction": fraction(ref_only, n),
        "alternative_only_fraction": fraction(alt_only, n),
        "loss_given_reference_selected": fraction(ref_only, both + ref_only),
        "loss_given_alternative_selected": fraction(alt_only, both + alt_only),
        "mcnemar_exact": {"discordant": discordant, "reference_only": ref_only,
                          "alternative_only": alt_only, "p_two_sided": p_value},
    }


def paired_block(universe, ref, alt):
    return {stage: paired_stage(universe, ref[stage], alt[stage]) for stage in ("pre", "post")}


def weighted_table(weights, ref, alt, stage):
    cells = {"both": 0.0, "reference_only": 0.0, "alternative_only": 0.0, "neither": 0.0}
    for event, weight in weights.items():
        key = ("both" if event in ref[stage] and event in alt[stage] else
               "reference_only" if event in ref[stage] else
               "alternative_only" if event in alt[stage] else "neither")
        cells[key] += weight
    return cells


def evaluate(roster_weights, roster_strata, reference, alternative, score_min, mass_window):
    arms = {"reference": select(reference, score_min, mass_window),
            "alternative": select(alternative, score_min, mass_window)}
    generated = len(roster_weights)
    universe = set(roster_weights)
    result = {
        "selection": {"score_min_exclusive": score_min, "mass_window_gev": list(mass_window)},
        "generated_events": generated,
        "arms": {name: arm_report(arm, generated) for name, arm in arms.items()},
    }
    strata = sorted({s for s in roster_strata.values() if s is not None})
    uniform = len(set(roster_weights.values())) == 1
    pooled = paired_block(universe, arms["reference"], arms["alternative"]) if uniform else None
    result["paired"] = pooled
    if not uniform:
        result["paired_note"] = ("pooled exact diagnostics omitted: event weights differ between strata; "
                                 "use paired_by_stratum and weighted_paired_tables")
    if strata:
        result["paired_by_stratum"] = {
            s: paired_block({e for e, v in roster_strata.items() if v == s},
                            arms["reference"], arms["alternative"]) for s in strata}
        result["weighted_paired_tables"] = {
            stage: weighted_table(roster_weights, arms["reference"], arms["alternative"], stage)
            for stage in ("pre", "post")}
    return result


def stratum_weight(text):
    name, sep, value = text.partition("=")
    try:
        weight = float(value)
    except ValueError:
        weight = float("nan")
    if not sep or not name or not (math.isfinite(weight) and weight > 0):
        raise argparse.ArgumentTypeError("expected NAME=WEIGHT with finite WEIGHT > 0")
    return name, weight


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True, help="reference-arm candidate CSV (columns below)")
    parser.add_argument("--alternative", required=True, help="alternative-arm candidate CSV (columns below)")
    parser.add_argument("--roster", required=True, help="generated-event roster CSV (columns below)")
    parser.add_argument("--score-min", type=float, default=SCORE_MIN,
                        help="candidate kept if score > this value (default %(default)s)")
    parser.add_argument("--mass-min", type=float, default=MASS_WINDOW_GEV[0],
                        help="lower mass edge in GeV, inclusive (default %(default)s)")
    parser.add_argument("--mass-max", type=float, default=MASS_WINDOW_GEV[1],
                        help="upper mass edge in GeV, inclusive (default %(default)s)")
    parser.add_argument("--stratum-weight", action="append", type=stratum_weight, default=[],
                        metavar="NAME=WEIGHT",
                        help="positive dataset-wide per-event weight for a roster stratum; repeat per "
                             "stratum; only for rosters with a 'stratum' column")
    parser.add_argument("--output", help="write the JSON report here instead of stdout")
    args = parser.parse_args(argv)
    if not args.mass_min < args.mass_max:
        parser.error("--mass-min must be below --mass-max")
    mapping = dict(args.stratum_weight)
    if len(mapping) != len(args.stratum_weight):
        parser.error("duplicate --stratum-weight name")
    args.stratum_weight = mapping
    return args


def main(argv=None):
    args = parse_args(argv)
    weights, strata = load_roster(args.roster, args.stratum_weight)
    reference = load_candidates(args.reference, weights)
    alternative = load_candidates(args.alternative, weights)
    result = evaluate(weights, strata, reference, alternative, args.score_min,
                      (args.mass_min, args.mass_max))
    text = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        Path(args.output).write_text(text + "\n")
    else:
        print(text)


if __name__ == "__main__":
    main()
