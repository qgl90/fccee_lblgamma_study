#!/usr/bin/env python3
"""Stage 2 v5: attach the RBDT score to one Stage-1 file and filter on it.

One Stage-1 ROOT file in, one Stage-2 ROOT file out. Every Stage-1 branch is
kept (including the nested photon-pair lists used by the pi0/eta/gamma-gamma
vetoes, the Armenteros variables and the fitted Lambda mass), so the output can
be augmented and filtered again later. Added per-event branches:

  v5_bdt_score     RVec<double>, one score per candidate, same order as lb_mass
  v5_bdt_pass      RVec<int>, score > --score-cut
  stage1_entry     row number in the Stage-1 file (the BDT split key; the
                   event filter renumbers rows)
  v5_bdt_split     0 train / 1 validation / 2 test for the samples the BDT was
                   trained on, -1 for samples it never saw (PHSP, eta, pi0)

With --filter (the production mode) only events with at least one candidate
above the cut are written; all candidates of a kept event are kept, select
candidates downstream with v5_bdt_pass.

Bookkeeping, in the .stage2.json sidecar and as hadd-summable
TParameter<Long64_t> objects in the ROOT file:
  eventsProcessed, eventsSelected     Stage-1 counters copied from the input
                                      (generated events, Stage-1 selected events)
  stage2_events_in/out, stage2_events_with_pass, stage2_candidates_in/pass,
  stage2_truth_{candidates,events}_{in,pass}   (truth = lb_truth_matched == 1,
                                      an evaluation label only)

The score is computed in a first event loop and looked up by row in the
second, writing loop: ROOT 6.36 fails ("could not retrieve value for column")
when the full-branch Snapshot follows a filter on the RBDT Define directly.
Both loops run single-threaded so rdfentry_ is the Stage-1 row number. Run in
the ROOT version that wrote the model (myenv/run, ROOT 6.36).
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import ROOT
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
import apply_v5_rbdt_stage2 as attach  # noqa: E402  (verified C++ feature recipes)
import audit_v5_bdt_features as audit  # noqa: E402

TRAINED_SAMPLES = ("signal", "zbb", "zcc", "zss")
SAMPLES = ("signal", "phsp", "lambda_eta", "lambda_pi0", "zbb", "zcc", "zss")
COUNTERS = ("events_in", "events_out", "events_with_pass", "candidates_in", "candidates_pass",
            "truth_candidates_in", "truth_candidates_pass", "truth_events_in", "truth_events_pass")

LOOKUP = r"""
namespace v5_stage2_filter {
using ROOT::VecOps::RVec;
std::vector<RVec<double>> scores;
std::vector<int> split;
int store(unsigned long long entry, const RVec<double>& s) {
  if (scores.size() <= entry) scores.resize(entry + 1);
  scores[entry] = s;
  return 0;
}
RVec<double> scoreAt(unsigned long long entry) { return scores.at(entry); }
int splitAt(unsigned long long entry) { return split.at(entry); }
void setSplit(const std::vector<int>& values) { split = values; }
}
"""


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def event_split(sample, source_file, n_entries, train_fraction, seed):
    """Same rule as train_v5_weighted_bdt.add_event_split, evaluated per Stage-1 row."""
    if sample not in TRAINED_SAMPLES:
        return np.full(n_entries, -1, dtype=np.int32)
    import train_v5_weighted_bdt as train
    frame = pd.DataFrame({"sample": sample, "source_file": source_file,
                          "event_entry": np.arange(n_entries)})
    labels = train.add_event_split(frame, train_fraction, seed)["split"]
    return labels.map({"train": 0, "validation": 1, "test": 2}).to_numpy(np.int32)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", type=Path, required=True, help="one Stage-1 ROOT file")
    ap.add_argument("--source-file", help="stable Stage-1 path used in the training split key; defaults to --input")
    ap.add_argument("--sample", required=True,
                    help="Stage-2 label. Only the training labels %s get the BDT event split "
                         "(use them only for the frozen training files); any other label, e.g. "
                         "%s or a new mode name, gets split -1 and all events count." % (TRAINED_SAMPLES, SAMPLES[1:4]))
    ap.add_argument("--model", type=Path, required=True, help="TMVA RBDT ROOT file")
    ap.add_argument("--features-json", type=Path, required=True)
    ap.add_argument("--training-summary", type=Path, required=True,
                    help="training_summary.json of the model (split seed and fraction)")
    ap.add_argument("--score-cut", type=float, required=True)
    ap.add_argument("--filter", action="store_true", help="write only events with a candidate above the cut")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--tree", default="events")
    args = ap.parse_args()

    features = json.loads(args.features_json.read_text())["features"]
    if features != list(audit.FEATURES) or len(features) != 27:
        raise ValueError("feature list differs from the canonical 27-feature v5 mapping")
    summary = json.loads(args.training_summary.read_text())
    if summary["features"] != features:
        raise ValueError("training_summary.json feature order differs from the feature JSON")
    model_file = ROOT.TFile.Open(str(args.model))
    recorded = model_file.Get("variables")
    if [str(recorded.At(i).GetString().Data()) for i in range(recorded.GetSize())] != features:
        raise ValueError("RBDT model feature order differs from the feature JSON")
    model_file.Close()

    ROOT.gROOT.SetBatch(True)
    ROOT.DisableImplicitMT()
    for library in ("libTMVA", "libTMVAUtils", "libROOTVecOps"):
        if ROOT.gSystem.Load(library) < 0:
            raise RuntimeError(f"could not load {library}")
    for code in (attach.CPP_HELPERS, attach.make_score_wrapper(features), LOOKUP):
        if not ROOT.gInterpreter.Declare(code):
            raise RuntimeError("could not compile the Stage-2 C++ helpers")
    ROOT.gInterpreter.ProcessLine(f"v5_stage2::initialize({json.dumps(str(args.model.resolve()))}, 1);")

    source = str(args.input)
    split_source = args.source_file or source
    branches = []
    for feature in features:
        for branch in audit.FEATURES[feature]["branches"]:
            if branch not in branches:
                branches.append(branch)
        if audit.FEATURES[feature].get("transform") == "lambda_slot" and "lb_lambda_slot" not in branches:
            branches.append("lb_lambda_slot")
    if "lb_mass" not in branches:
        branches.append("lb_mass")

    # Pass 1: score every candidate, store it by row, count before/after the cut.
    cut = f"{args.score_cut:.17g}"
    df1 = ROOT.RDataFrame(args.tree, source)
    columns = [str(c) for c in df1.GetColumnNames()]
    has_truth = "lb_truth_matched" in columns
    df1 = (df1.Define("v5_bdt_score", "v5_stage2::scoreCandidates(rdfslot_," + ",".join(branches) + ")")
              .Define("v5_stored", "v5_stage2_filter::store(rdfentry_, v5_bdt_score)")
              .Define("v5_bdt_pass", f"v5_stage2::pass(v5_bdt_score, {cut}, true)")
              .Define("v5_n_cand", "static_cast<unsigned long long>(lb_mass.size())")
              .Define("v5_n_pass", "v5_stage2::count(v5_bdt_pass)")
              .Define("v5_any_pass", "v5_stage2::anyPass(v5_bdt_pass) ? 1ull : 0ull"))
    booked = {"events_in": df1.Count(),
              "stored": df1.Sum["int"]("v5_stored"),
              "candidates_in": df1.Sum["unsigned long long"]("v5_n_cand"),
              "candidates_pass": df1.Sum["unsigned long long"]("v5_n_pass"),
              "events_with_pass": df1.Sum["unsigned long long"]("v5_any_pass")}
    if has_truth:
        df1 = (df1.Define("v5_truth", "v5_stage2::eligible(lb_truth_matched, true)")
                  .Define("v5_n_truth", "v5_stage2::count(v5_truth)")
                  .Define("v5_n_pass_truth", "v5_stage2::count(v5_stage2::selected(v5_bdt_pass, v5_truth))")
                  .Define("v5_any_truth", "v5_n_truth > 0 ? 1ull : 0ull")
                  .Define("v5_any_pass_truth", "v5_n_pass_truth > 0 ? 1ull : 0ull"))
        booked.update({"truth_candidates_in": df1.Sum["unsigned long long"]("v5_n_truth"),
                       "truth_candidates_pass": df1.Sum["unsigned long long"]("v5_n_pass_truth"),
                       "truth_events_in": df1.Sum["unsigned long long"]("v5_any_truth"),
                       "truth_events_pass": df1.Sum["unsigned long long"]("v5_any_pass_truth")})
    counts = {name: int(result.GetValue()) for name, result in booked.items()}
    counts.pop("stored")
    n_entries = counts["events_in"]
    if int(ROOT.v5_stage2_filter.scores.size()) != n_entries:
        raise RuntimeError("pass 1 did not store one score vector per Stage-1 row")

    # Event-level BDT split, from the training's own rule and seed.
    split = event_split(args.sample, split_source, n_entries,
                        summary["training_fraction_of_unique_events"], summary["seed"])
    split_vec = ROOT.std.vector["int"](split.tolist())
    ROOT.v5_stage2_filter.setSplit(split_vec)

    # Pass 2: look the scores up by row, filter, write every branch.
    for element in ("int", "float"):
        if any(str(ROOT.RDataFrame(args.tree, source).GetColumnType(c)) == f"ROOT::VecOps::RVec<vector<{element}>>"
               for c in columns if c.startswith("gamma_combo")):
            ROOT.gInterpreter.GenerateDictionary(f"ROOT::VecOps::RVec<std::vector<{element}>>", "vector;ROOT/RVec.hxx")
    df2 = (ROOT.RDataFrame(args.tree, source)
              .Define("stage1_entry", "static_cast<unsigned long long>(rdfentry_)")
              .Define("v5_bdt_score", "v5_stage2_filter::scoreAt(rdfentry_)")
              .Define("v5_bdt_pass", f"v5_stage2::pass(v5_bdt_score, {cut}, true)")
              .Define("v5_bdt_split", "v5_stage2_filter::splitAt(rdfentry_)"))
    if args.filter:
        df2 = df2.Filter("v5_stage2::anyPass(v5_bdt_pass)", "at least one candidate above the BDT cut")
    out_columns = columns + ["stage1_entry", "v5_bdt_score", "v5_bdt_pass", "v5_bdt_split"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    options = ROOT.RDF.RSnapshotOptions()
    options.fMode = "RECREATE"
    df2.Snapshot(args.tree, str(args.output), out_columns, options)

    # Verify the written file against the input and the pass-1 counts.
    with uproot.open(source) as src, uproot.open(args.output) as out:
        stage1 = {name: int(src[name].member("fVal")) for name in ("eventsProcessed", "eventsSelected") if name in src}
        reference = src[args.tree]["event_entry"].array(library="np")
        written = out[args.tree].arrays(["stage1_entry", "event_entry", "v5_bdt_pass", "lb_mass", "v5_bdt_score"])
    counts["events_out"] = len(written)
    expected_out = counts["events_with_pass"] if args.filter else n_entries
    if counts["events_out"] != expected_out:
        raise RuntimeError(f"wrote {counts['events_out']} events, expected {expected_out}")
    rows = written["stage1_entry"].to_numpy()
    if len(rows) and not (reference[rows] == written["event_entry"].to_numpy()).all():
        raise RuntimeError("stage1_entry does not point at the same Stage-1 events")
    import awkward as ak
    if not ak.all(ak.num(written["v5_bdt_score"]) == ak.num(written["lb_mass"])):
        raise RuntimeError("score vectors are not aligned with lb_mass")
    if args.filter and int(ak.sum(written["v5_bdt_pass"])) != counts["candidates_pass"]:
        raise RuntimeError("passing candidates in the output differ from the pass-1 count")

    root_file = ROOT.TFile.Open(str(args.output), "UPDATE")
    for name, value in stage1.items():
        root_file.WriteObject(ROOT.TParameter["Long64_t"](name, value), name)
    for name in COUNTERS:
        if name in counts:
            root_file.WriteObject(ROOT.TParameter["Long64_t"](f"stage2_{name}", counts[name]), f"stage2_{name}")
    root_file.Close()

    def ratio(num, den):
        return num / den if den else None
    efficiencies = {
        "stage1_event_efficiency": ratio(stage1.get("eventsSelected", 0), stage1.get("eventsProcessed", 0)),
        "stage2_event_efficiency": ratio(counts["events_out"], counts["events_in"]),
        "stage2_candidate_efficiency": ratio(counts["candidates_pass"], counts["candidates_in"]),
        "stage1_x_stage2_event_efficiency": ratio(counts["events_out"], stage1.get("eventsProcessed", 0)),
    }
    if has_truth:
        efficiencies.update({
            "stage2_truth_candidate_efficiency": ratio(counts["truth_candidates_pass"], counts["truth_candidates_in"]),
            "stage2_truth_event_efficiency": ratio(counts["truth_events_pass"], counts["truth_events_in"])})
    split_counts = {name: int((split[rows] == code).sum()) for name, code in
                    (("train", 0), ("validation", 1), ("test", 2), ("untrained", -1))}
    meta = {
        "stage": "Stage 2 v5 BDT filter", "sample": args.sample,
        "input": split_source, "local_input": str(args.input),
        "output": str(args.output), "score_cut": args.score_cut, "score_cut_operator": ">",
        "event_filter": args.filter, "stage1_counters": stage1, "stage2_counts": counts,
        "efficiencies": efficiencies, "written_events_by_bdt_split": split_counts,
        "bdt_split_rule": {"train_fraction": summary["training_fraction_of_unique_events"],
                           "seed": summary["seed"], "key": ["sample", "source_file", "stage1_entry"],
                           "trained_samples": list(TRAINED_SAMPLES)},
        "model": str(args.model), "model_sha256": sha256(args.model),
        "features_json": str(args.features_json), "features": features,
        "root_version": str(ROOT.gROOT.GetVersion()),
        "semantics": ("Counts are per file. pass = score > cut. Truth counts use lb_truth_matched == 1 "
                      "as a label only. Kept events retain all candidates; select with v5_bdt_pass. "
                      "Use only v5_bdt_split 1/2 (validation/test) or -1 events for yields and shapes."),
    }
    sidecar = args.output.with_suffix(args.output.suffix + ".stage2.json")
    sidecar.write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps({"output": str(args.output), "counts": counts, "efficiencies": efficiencies,
                      "split": split_counts}), flush=True)


if __name__ == "__main__":
    main()
