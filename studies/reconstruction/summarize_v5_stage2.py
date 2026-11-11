#!/usr/bin/env python3
"""Sum the per-file v5 Stage-2 sidecars into a per-sample selection cutflow.

For every sample directory under --stage2-dir the per-file .stage2.json
counts are summed and the Stage-1 inventory is checked for inputs without a
Stage-2 output. Efficiencies have explicit denominators:

  stage1_event_eff     = eventsSelected / eventsProcessed  (Stage-1 events per generated event)
  stage2_event_eff     = stage2 events_out / Stage-1 events_in
  stage2_candidate_eff = candidates above the cut / Stage-1 candidates
  total_event_eff      = stage2 events_out / eventsProcessed
  truth_* as above for lb_truth_matched == 1 candidates/events (signal-like samples)

Writes stage2_summary.json and stage2_summary.md into --output-dir.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from make_v5_stage2_queue import SAMPLES  # noqa: E402

SUM_KEYS = ("events_in", "events_out", "events_with_pass", "candidates_in", "candidates_pass",
            "truth_candidates_in", "truth_candidates_pass", "truth_events_in", "truth_events_pass")


def ratio(num, den):
    return num / den if den else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage2-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--samples", default=",".join(SAMPLES))
    ap.add_argument("--max-files", type=int, default=0,
                    help="compare with only the first N Stage-1 inputs per sample (tests)")
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result = {"stage2_dir": str(args.stage2_dir), "samples": {}}
    for name in args.samples.split(","):
        label, base, pattern = SAMPLES[name]
        inputs = sorted(base.glob(pattern))[: args.max_files or None]
        expected = {f"{p.parent.name}__{p.stem}" for p in inputs}
        sidecars = sorted((args.stage2_dir / name).glob("*.root.stage2.json"))
        found = {s.name[: -len(".root.stage2.json")] for s in sidecars}
        totals = {k: 0 for k in SUM_KEYS}
        stage1 = {"eventsProcessed": 0, "eventsSelected": 0}
        split = {"train": 0, "validation": 0, "test": 0, "untrained": 0}
        cuts = set()
        for path in sidecars:
            meta = json.loads(path.read_text())
            cuts.add(meta["score_cut"])
            for key in SUM_KEYS:
                totals[key] += meta["stage2_counts"].get(key, 0)
            for key in stage1:
                stage1[key] += meta["stage1_counters"].get(key, 0)
            for key in split:
                split[key] += meta["written_events_by_bdt_split"].get(key, 0)
        if stage1["eventsSelected"] != totals["events_in"]:
            raise ValueError(f"{name}: Stage-1 eventsSelected differs from Stage-2 events_in")
        result["samples"][name] = {
            "sample_label": label, "stage1_inputs": len(inputs), "stage2_outputs": len(found & expected),
            "missing_outputs": sorted(expected - found), "unexpected_outputs": sorted(found - expected),
            "score_cuts": sorted(cuts), "stage1_counters": stage1, "stage2_counts": totals,
            "written_events_by_bdt_split": split,
            "efficiencies": {
                "stage1_event_eff": ratio(stage1["eventsSelected"], stage1["eventsProcessed"]),
                "stage2_event_eff": ratio(totals["events_out"], totals["events_in"]),
                "stage2_candidate_eff": ratio(totals["candidates_pass"], totals["candidates_in"]),
                "total_event_eff": ratio(totals["events_out"], stage1["eventsProcessed"]),
                "truth_candidate_eff": ratio(totals["truth_candidates_pass"], totals["truth_candidates_in"]),
                "truth_event_eff": ratio(totals["truth_events_pass"], totals["truth_events_in"]),
            },
        }
    (args.output_dir / "stage2_summary.json").write_text(json.dumps(result, indent=1) + "\n")

    def fmt(x, pct=True):
        if x is None:
            return "–"
        return f"{100 * x:.3g}%" if pct else f"{x:,}"
    lines = ["| Sample | Files (out/in) | Generated | Stage 1 events | Stage 2 events | Stage 1 cands | Stage 2 cands "
             "| ε S1 ev | ε S2 ev | ε S2 cand | ε total ev | truth cand S1→S2 | ε truth cand |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, r in result["samples"].items():
        c, e, s1 = r["stage2_counts"], r["efficiencies"], r["stage1_counters"]
        lines.append(f"| {name} | {r['stage2_outputs']}/{r['stage1_inputs']} | {s1['eventsProcessed']:,} | "
                     f"{c['events_in']:,} | {c['events_out']:,} | {c['candidates_in']:,} | {c['candidates_pass']:,} | "
                     f"{fmt(e['stage1_event_eff'])} | {fmt(e['stage2_event_eff'])} | {fmt(e['stage2_candidate_eff'])} | "
                     f"{fmt(e['total_event_eff'])} | {c['truth_candidates_in']:,}→{c['truth_candidates_pass']:,} | "
                     f"{fmt(e['truth_candidate_eff'])} |")
    (args.output_dir / "stage2_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    for name, r in result["samples"].items():
        if r["missing_outputs"]:
            print(f"[{name}] {len(r['missing_outputs'])} Stage-1 inputs without Stage-2 output")


if __name__ == "__main__":
    main()
