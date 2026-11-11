#!/usr/bin/env python3
"""Attach the trained v5 RBDT score to Stage-1 candidate branches.

The input remains event-oriented: candidate variables and ``v5_bdt_score``
are vectors with the same candidate ordering as ``lb_mass``. By default all
events and candidates are written. ``--score-cut`` adds an aligned boolean
candidate mask; ``--filter-events-with-passing-candidate`` can additionally
drop events with no passing candidate.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import ROOT
import uproot

import audit_v5_bdt_features as audit


CPP_HELPERS = r"""
#include <ROOT/RVec.hxx>
#include <TMVA/RBDT.hxx>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>
namespace v5_stage2 {
using ROOT::VecOps::RVec;
#include <RVersion.h>
#if ROOT_VERSION_CODE >= ROOT_VERSION(6, 32, 0)
using RBDT_t = TMVA::Experimental::RBDT;    // ROOT >= 6.32: RBDT is no longer a template
#else
using RBDT_t = TMVA::Experimental::RBDT<>;  // ROOT 6.28 (Key4hep 2024-03-10)
#endif
static std::vector<RBDT_t*> models;
void initialize(const std::string& path, unsigned int nSlots) {
  if (!models.empty()) throw std::runtime_error("v5 Stage-2 RBDT was initialized twice");
  // Give each RDF slot its own reader instance for safe implicit-MT inference.
  for (unsigned int i=0; i<nSlots; ++i)
    models.push_back(new RBDT_t("v5_weighted_bdt", path));
}
template <class T> RVec<double> asDouble(const T& values, bool isFT=false) {
  RVec<double> out; out.reserve(values.size());
  for (const auto& item : values) {
    double x = static_cast<double>(item);
    if (!std::isfinite(x) || x <= -998. || (isFT && x == -1.))
      x = std::numeric_limits<double>::quiet_NaN();
    out.push_back(x);
  }
  return out;
}
template <class V, class I> RVec<double> atSlot(const V& values, const I& slots) {
  RVec<double> out; out.reserve(slots.size());
  for (const auto& raw : slots) {
    const auto i = static_cast<long long>(raw);
    if (i < 0 || static_cast<std::size_t>(i) >= values.size())
      out.push_back(std::numeric_limits<double>::quiet_NaN());
    else {
      double x = static_cast<double>(values[i]);
      out.push_back((std::isfinite(x) && x > -998.) ? x :
                    std::numeric_limits<double>::quiet_NaN());
    }
  }
  return out;
}
RVec<double> eta(const RVec<double>& px, const RVec<double>& py,
                 const RVec<double>& pz) {
  if (px.size()!=py.size() || px.size()!=pz.size())
    throw std::runtime_error("eta input candidate lengths differ");
  RVec<double> out; out.reserve(px.size());
  for (std::size_t i=0; i<px.size(); ++i) {
    const double pt=std::hypot(px[i],py[i]);
    out.push_back((std::isfinite(pt) && std::isfinite(pz[i]) && pt>0.) ?
                   std::asinh(pz[i]/pt) : std::numeric_limits<double>::quiet_NaN());
  }
  return out;
}
RVec<double> momentum(const RVec<double>& px, const RVec<double>& py,
                      const RVec<double>& pz) {
  if (px.size()!=py.size() || px.size()!=pz.size())
    throw std::runtime_error("momentum input candidate lengths differ");
  RVec<double> out; out.reserve(px.size());
  for (std::size_t i=0; i<px.size(); ++i)
    out.push_back(std::sqrt(px[i]*px[i]+py[i]*py[i]+pz[i]*pz[i]));
  return out;
}
RVec<double> ratio(const RVec<double>& num, const RVec<double>& den) {
  if (num.size()!=den.size()) throw std::runtime_error("ratio candidate lengths differ");
  RVec<double> out; out.reserve(num.size());
  for (std::size_t i=0; i<num.size(); ++i)
    out.push_back((std::isfinite(num[i]) && std::isfinite(den[i]) && den[i]!=0.) ?
                   num[i]/den[i] : std::numeric_limits<double>::quiet_NaN());
  return out;
}
RVec<double> lambdaEnergy(const RVec<double>& px, const RVec<double>& py,
                          const RVec<double>& pz, const RVec<double>& mass) {
  if (px.size()!=py.size() || px.size()!=pz.size() || px.size()!=mass.size())
    throw std::runtime_error("Lambda energy input candidate lengths differ");
  RVec<double> out; out.reserve(px.size());
  for (std::size_t i=0; i<px.size(); ++i)
    out.push_back(std::sqrt(px[i]*px[i]+py[i]*py[i]+pz[i]*pz[i]+mass[i]*mass[i]));
  return out;
}
RVec<double> score(unsigned int slot, const std::array<RVec<double>,27>& x) {
  if (slot >= models.size()) throw std::runtime_error("invalid RDF slot for v5 RBDT");
  const auto n=x[0].size();
  for (std::size_t j=1; j<x.size(); ++j)
    if (x[j].size()!=n) throw std::runtime_error("BDT feature candidate lengths differ");
  RVec<double> out; out.reserve(n);
  std::vector<float> row(27);
  for (std::size_t i=0; i<n; ++i) {
    for (std::size_t j=0; j<x.size(); ++j) row[j]=static_cast<float>(x[j][i]);
    const auto response=models[slot]->Compute(row);
    out.push_back(response.empty() ? std::numeric_limits<double>::quiet_NaN() : response[0]);
  }
  return out;
}
RVec<int> pass(const RVec<double>& score, double cut, bool strict=true) {
  RVec<int> out; out.reserve(score.size());
  for (double x : score) out.push_back(std::isfinite(x) &&
      (strict ? x > cut : x >= cut) ? 1 : 0);
  return out;
}
bool anyPass(const RVec<int>& flags) {
  for (int x : flags) if (x) return true;
  return false;
}
RVec<int> eligible(const RVec<int>& truth, int mode) {
  RVec<int> out; out.reserve(truth.size());
  for (int x : truth)
    out.push_back(mode == 0 ? 1 : (mode == 1 ? (x == 1) : (x != 1)));
  return out;
}
RVec<int> selected(const RVec<int>& pass, const RVec<int>& keep) {
  if (pass.size()!=keep.size()) throw std::runtime_error("pass/truth candidate lengths differ");
  RVec<int> out; out.reserve(pass.size());
  for (std::size_t i=0; i<pass.size(); ++i) out.push_back(pass[i] && keep[i]);
  return out;
}
unsigned long long count(const RVec<int>& flags) {
  unsigned long long n=0; for (int x : flags) n += (x != 0); return n;
}
}
"""


def feature_expression(name, branch_names=None):
    """Translate the canonical Parquet feature recipe into C++ RDF code."""
    spec = audit.FEATURES[name]
    branches = spec["branches"]
    if branch_names is not None:
        branches = [branch_names[b] for b in branches]
        slot_branch = branch_names["lb_lambda_slot"]
    else:
        slot_branch = "lb_lambda_slot"

    def vec(branch, is_ft=False):
        return f"v5_stage2::asDouble({branch}, {'true' if is_ft else 'false'})"

    transform = spec.get("transform")
    if transform == "lambda_slot":
        return f"v5_stage2::atSlot({branches[0]}, {slot_branch})"
    if transform == "eta_gamma":
        return "v5_stage2::eta(" + ", ".join(vec(b) for b in branches) + ")"
    if transform == "eta_lb":
        return "v5_stage2::eta(" + ", ".join(vec(b) for b in branches) + ")"
    if transform == "lambda_p":
        return "v5_stage2::momentum(" + ", ".join(vec(b) for b in branches) + ")"
    if transform == "ratio":
        return f"v5_stage2::ratio({vec(branches[0])}, {vec(branches[1])})"
    if transform == "lambda_ratio":
        numerator = vec(branches[0])
        energy = "v5_stage2::lambdaEnergy(" + ", ".join(vec(b) for b in branches[1:]) + ")"
        return f"v5_stage2::ratio({numerator}, {energy})"
    is_ft = name.startswith("ft_")
    return vec(branches[0], is_ft)


def make_score_wrapper(features):
    source_branches = []
    for feature in features:
        for branch in audit.FEATURES[feature]["branches"]:
            if branch not in source_branches:
                source_branches.append(branch)
        if audit.FEATURES[feature].get("transform") == "lambda_slot" and \
                "lb_lambda_slot" not in source_branches:
            source_branches.append("lb_lambda_slot")
    if "lb_mass" not in source_branches:
        source_branches.append("lb_mass")
    aliases = {name: f"b{i}" for i, name in enumerate(source_branches)}
    templates = ",".join(f"class T{i}" for i in range(len(source_branches)))
    parameters = ",".join(
        f"const T{i}& {aliases[name]}" for i, name in enumerate(source_branches))
    arguments = ",".join(aliases[name] for name in source_branches)
    feature_values = ",\n".join(
        feature_expression(name, aliases) for name in features)
    candidate_mass = aliases["lb_mass"]
    return (
        f"namespace v5_stage2 {{ template<{templates}> "
        f"RVec<double> scoreCandidates(unsigned int slot,{parameters}) {{ "
        f"(void)std::tie({arguments}); "
        f"std::array<RVec<double>,27> x{{{{{feature_values}}}}}; "
        f"if (x[0].size()!={candidate_mass}.size()) "
        f"throw std::runtime_error(\"BDT score length differs from lb_mass candidate count\"); "
        f"return score(slot,x); }} }}")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_source_counters(paths):
    per_file = {}
    for path in paths:
        values = {}
        with uproot.open(path) as root_file:
            for name in ("eventsProcessed", "eventsSelected"):
                if name in root_file:
                    value = getattr(root_file[name], "value", None)
                    if value is not None:
                        values[name] = int(value)
            if "events" in root_file:
                values.setdefault("tree_entries", int(root_file["events"].num_entries))
        per_file[str(path.resolve())] = values
    totals = {}
    for name in ("eventsProcessed", "eventsSelected", "tree_entries"):
        if all(name in values for values in per_file.values()):
            totals[name] = sum(values[name] for values in per_file.values())
    return per_file, totals


def write_source_counters(output, totals):
    # Keep the Stage-1 denominators available to downstream ROOT/uproot tools.
    counters = {name: totals[name] for name in ("eventsProcessed", "eventsSelected")
                if name in totals}
    if not counters:
        return
    root_file = ROOT.TFile.Open(str(output), "UPDATE")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot update Stage-2 output {output} with counters")
    for name, value in counters.items():
        parameter = ROOT.TParameter["long long"](name, int(value))
        root_file.WriteObject(parameter, name)
    root_file.Close()


SELECTION_COUNTERS = ("events_in", "events_out", "events_with_pass", "candidates_in",
                      "candidates_pass", "truth_candidates_in", "truth_candidates_pass",
                      "truth_events_in", "truth_events_pass")


def write_selection_counters(output, counts):
    """Store the per-file selection counts as hadd-summable TParameters."""
    root_file = ROOT.TFile.Open(str(output), "UPDATE")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot update Stage-2 output {output} with selection counters")
    for name in SELECTION_COUNTERS:
        if name in counts:
            parameter = ROOT.TParameter["Long64_t"](f"stage2_{name}", int(counts[name]))
            root_file.WriteObject(parameter, f"stage2_{name}")
    root_file.Close()


def selection_efficiencies(counts):
    def ratio(num, den):
        return counts[num] / counts[den] if counts.get(den) else None
    out = {"event_efficiency": ratio("events_out", "events_in"),
           "candidate_efficiency": ratio("candidates_pass", "candidates_in")}
    if "truth_candidates_in" in counts:
        out.update({"truth_candidate_efficiency": ratio("truth_candidates_pass", "truth_candidates_in"),
                    "truth_event_efficiency": ratio("truth_events_pass", "truth_events_in")})
    return out


def verify_stage1_entry(inputs, output, tree):
    """Check that stage1_entry points at the same events in the Stage-1 input."""
    if len(inputs) != 1:
        return  # rdfentry_ runs over the chained inputs; per-file checks need one input
    with uproot.open(inputs[0]) as source, uproot.open(output) as saved:
        reference = source[tree]["event_entry"].array(library="np")
        written = saved[tree].arrays(["stage1_entry", "event_entry"], library="np")
    if len(written["stage1_entry"]) and not (
            (written["stage1_entry"] < len(reference)).all() and
            (reference[written["stage1_entry"]] == written["event_entry"]).all()):
        raise RuntimeError("stage1_entry does not reproduce the Stage-1 event_entry of the written events")


def main():
    print("[stage2] loading RBDT model and feature mapping", flush=True)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, nargs="+", required=True,
                        help="One or more Stage-1 ROOT files")
    parser.add_argument("--model", type=Path, required=True,
                        help="TMVA RBDT ROOT model exported by the training script")
    parser.add_argument("--features-json", type=Path, required=True,
                        help="selected_features.json used to train the model")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--tree", default="events")
    parser.add_argument("--threads", type=int, default=8,
                        help="RDataFrame implicit-MT threads; use 0 to disable")
    parser.add_argument("--score-cut", type=float,
                        help="Add per-candidate v5_bdt_pass flags; does not cut candidates")
    parser.add_argument("--filter-events-with-passing-candidate", action="store_true",
                        help="With --score-cut, keep events having at least one passing candidate")
    parser.add_argument("--sample-id", type=int,
                        help="Integer species label stored in every output event")
    parser.add_argument("--candidate-weight", type=float,
                        help="Expected physical weight per eligible candidate")
    parser.add_argument("--stage1-efficiency", type=float,
                        help="Stage-1 selected/generated event efficiency for this species")
    parser.add_argument("--stage2-bdt-efficiency", type=float,
                        help="BDT-passing/Stage-1 eligible candidate efficiency")
    parser.add_argument("--signal-truth-only", action="store_true",
                        help="Define the analysis candidate population as truth-matched candidates")
    parser.add_argument("--all-candidates", action="store_true",
                        help="Include every candidate for a forced background/control sample")
    parser.add_argument("--add-analysis-selection", action="store_true",
                        help="Add aligned v5_analysis_candidate and v5_bdt_selected vectors")
    parser.add_argument("--skip-source-counters", action="store_true",
                        help="Do not write combined Stage-1 TParameters into this per-sample file")
    parser.add_argument("--write-feature-columns", action="store_true",
                        help="Also save the 27 transformed model inputs as candidate vectors (validation only)")
    args = parser.parse_args()
    if args.threads < 0:
        parser.error("--threads cannot be negative")
    if args.filter_events_with_passing_candidate and args.score_cut is None:
        parser.error("event filtering requires --score-cut")
    if args.signal_truth_only and args.all_candidates:
        parser.error("--signal-truth-only and --all-candidates are mutually exclusive")
    for path in [*args.input, args.model, args.features_json]:
        if not path.exists():
            parser.error(f"Input does not exist: {path}")

    feature_meta = json.loads(args.features_json.read_text())
    features = feature_meta["features"]
    if features != list(audit.FEATURES):
        raise ValueError("Training feature order differs from the canonical v5 Parquet mapping")
    if len(features) != 27:
        raise ValueError(f"Expected 27 trained features, found {len(features)}")

    model_file = ROOT.TFile.Open(str(args.model))
    if not model_file or model_file.IsZombie():
        raise RuntimeError(f"Cannot open RBDT model {args.model}")
    recorded = model_file.Get("variables")
    if not recorded:
        raise RuntimeError("RBDT file is missing its 'variables' feature-order list")
    model_features = [str(recorded.At(i).GetString().Data())
                      for i in range(recorded.GetSize())]
    if model_features != features:
        raise ValueError("RBDT feature order does not match selected_features.json")
    model_file.Close()
    print("[stage2] checked RBDT feature ordering", flush=True)

    ROOT.gROOT.SetBatch(True)
    for library in ("libTMVA", "libTMVAUtils", "libROOTVecOps"):
        if ROOT.gSystem.Load(library) < 0:
            raise RuntimeError(f"Could not load ROOT library {library}")
    print("[stage2] loaded TMVA/ROOT libraries", flush=True)
    if args.threads > 0:
        ROOT.EnableImplicitMT(args.threads)
        n_slots = int(ROOT.GetThreadPoolSize())
    else:
        n_slots = 1
    ROOT.gInterpreter.Declare(CPP_HELPERS)
    print("[stage2] declared RBDT helper code", flush=True)
    score_wrapper = make_score_wrapper(features)
    if not ROOT.gInterpreter.Declare(score_wrapper):
        raise RuntimeError("Could not compile the v5 feature-vector score wrapper")
    print("[stage2] compiled feature wrapper", flush=True)
    model_path_cpp = json.dumps(str(args.model.resolve()))
    ROOT.gInterpreter.ProcessLine(
        f"v5_stage2::initialize({model_path_cpp}, {n_slots});")
    print(f"[stage2] initialized RBDT for {n_slots} RDF slots", flush=True)

    df = ROOT.RDataFrame(args.tree, [str(path) for path in args.input])
    source_columns = [str(name) for name in df.GetColumnNames()]
    required = set()
    for spec in audit.FEATURES.values():
        required.update(spec["branches"])
    required.add("lb_mass")
    missing = sorted(required.difference(source_columns))
    if missing:
        raise RuntimeError(f"Stage-1 input lacks required v5 branches: {missing}")

    source_branches = []
    for feature in features:
        for branch in audit.FEATURES[feature]["branches"]:
            if branch not in source_branches:
                source_branches.append(branch)
        if audit.FEATURES[feature].get("transform") == "lambda_slot" and \
                "lb_lambda_slot" not in source_branches:
            source_branches.append("lb_lambda_slot")
    if "lb_mass" not in source_branches:
        source_branches.append("lb_mass")
    metadata_counts = {}
    if args.score_cut is not None and args.add_analysis_selection:
        if "lb_truth_matched" not in source_columns:
            raise RuntimeError("Analysis candidate selection requires lb_truth_matched")
        truth_mode = "1" if args.signal_truth_only else ("0" if args.all_candidates else "2")
        df = (df.Define("v5_analysis_candidate",
                        f"v5_stage2::eligible(lb_truth_matched, {truth_mode})")
                .Define("v5_n_analysis_candidates",
                        "v5_stage2::count(v5_analysis_candidate)"))
        print("[stage2] counting Stage-1 analysis candidates", flush=True)
        eligible_candidates = int(df.Sum("v5_n_analysis_candidates").GetValue())
        print(f"[stage2] eligible candidates: {eligible_candidates}", flush=True)
    else:
        eligible_candidates = 0
    df = df.Define("v5_bdt_score", "v5_stage2::scoreCandidates(rdfslot_," +
                   ",".join(source_branches) + ")")
    # Stage-1 row number of each event. The BDT split hashes (sample, source
    # file, Stage-1 row), and the event filter renumbers rows, so keep it.
    # Its correspondence to the input rows is verified after writing.
    df = df.Define("stage1_entry", "static_cast<unsigned long long>(rdfentry_)")
    output_columns = source_columns + ["v5_bdt_score", "stage1_entry"]
    if args.write_feature_columns:
        for feature in features:
            name = f"v5_feature_{feature}"
            df = df.Define(name, feature_expression(feature))
            output_columns.append(name)
    if args.score_cut is not None:
        df = df.Define("v5_bdt_pass", f"v5_stage2::pass(v5_bdt_score, {args.score_cut:.17g}, true)")
        output_columns.append("v5_bdt_pass")
        if args.add_analysis_selection:
            df = df.Define("v5_bdt_selected",
                           "v5_stage2::selected(v5_bdt_pass, v5_analysis_candidate)")
            output_columns.extend(["v5_analysis_candidate", "v5_bdt_selected"])
        if args.sample_id is not None:
            df = df.Define("sample_id", str(args.sample_id))
            output_columns.append("sample_id")
        if args.candidate_weight is not None:
            df = df.Define("v5_expected_candidate_weight",
                           repr(float(args.candidate_weight)))
            output_columns.append("v5_expected_candidate_weight")
        if args.stage1_efficiency is not None:
            df = df.Define("stage1_efficiency", repr(float(args.stage1_efficiency)))
            output_columns.append("stage1_efficiency")
        # Selection bookkeeping, booked here so it runs in the Snapshot event
        # loop. "pass" means score > cut. Truth counts (lb_truth_matched == 1)
        # are evaluation labels only; they do not affect the selection.
        has_truth = "lb_truth_matched" in source_columns
        counts_df = (df.Define("v5_n_cand", "static_cast<unsigned long long>(lb_mass.size())")
                       .Define("v5_n_pass", "v5_stage2::count(v5_bdt_pass)")
                       .Define("v5_any_pass", "v5_stage2::anyPass(v5_bdt_pass) ? 1ull : 0ull"))
        if has_truth:
            counts_df = (counts_df
                .Define("v5_truth", "v5_stage2::eligible(lb_truth_matched, true)")
                .Define("v5_n_truth", "v5_stage2::count(v5_truth)")
                .Define("v5_n_pass_truth", "v5_stage2::count(v5_stage2::selected(v5_bdt_pass, v5_truth))")
                .Define("v5_any_truth", "v5_n_truth > 0 ? 1ull : 0ull")
                .Define("v5_any_pass_truth", "v5_n_pass_truth > 0 ? 1ull : 0ull"))
        booked = {"events_in": counts_df.Count(),
                  "candidates_in": counts_df.Sum["unsigned long long"]("v5_n_cand"),
                  "candidates_pass": counts_df.Sum["unsigned long long"]("v5_n_pass"),
                  "events_with_pass": counts_df.Sum["unsigned long long"]("v5_any_pass")}
        if has_truth:
            booked.update({
                "truth_candidates_in": counts_df.Sum["unsigned long long"]("v5_n_truth"),
                "truth_candidates_pass": counts_df.Sum["unsigned long long"]("v5_n_pass_truth"),
                "truth_events_in": counts_df.Sum["unsigned long long"]("v5_any_truth"),
                "truth_events_pass": counts_df.Sum["unsigned long long"]("v5_any_pass_truth")})
        if args.filter_events_with_passing_candidate:
            mask = "v5_bdt_selected" if args.add_analysis_selection else "v5_bdt_pass"
            df = df.Filter(f"v5_stage2::anyPass({mask})",
                           "at least one candidate passes the v5 BDT threshold")
        booked["events_out"] = df.Count()
    else:
        metadata_counts = {}
        booked = {}

    args.output.parent.mkdir(parents=True, exist_ok=True)
    print(f"[stage2] snapshotting {len(args.input)} input files to {args.output}", flush=True)
    # Stage-1 stores same-hemisphere photon indices as RVec<vector<int>>.
    # This nested collection is present in the input but its collection proxy
    # is not preloaded in the Key4hep ROOT stack used for production.
    # Both nested pair-list types (index and mass) need a CollectionProxy to be
    # written; without the float one ROOT 6.36 Snapshot fails with a null
    # branch address. These branches carry the pi0/eta veto pair lists.
    nested_types = {str(df.GetColumnType(c)) for c in source_columns
                    if str(df.GetColumnType(c)).startswith("ROOT::VecOps::RVec<vector<")}
    for element in ("int", "float"):
        if f"ROOT::VecOps::RVec<vector<{element}>>" in nested_types:
            ROOT.gInterpreter.GenerateDictionary(
                f"ROOT::VecOps::RVec<std::vector<{element}>>", "vector;ROOT/RVec.hxx")
    options = ROOT.RDF.RSnapshotOptions()
    options.fMode = "RECREATE"
    df.Snapshot(args.tree, str(args.output), output_columns, options)
    output_file = ROOT.TFile.Open(str(args.output))
    if not output_file or output_file.IsZombie():
        raise RuntimeError(f"Stage-2 Snapshot did not create {args.output}")
    output_tree = output_file.Get(args.tree)
    if not output_tree:
        raise RuntimeError(f"Stage-2 output is missing tree {args.tree}")
    entries = int(output_tree.GetEntries())
    output_file.Close()
    if args.score_cut is not None and args.add_analysis_selection:
        selected_df = ROOT.RDataFrame(args.tree, str(args.output))
        passing_candidates = int(
            selected_df.Define("v5_n_selected_candidates",
                                "v5_stage2::count(v5_bdt_selected)")
            .Sum("v5_n_selected_candidates").GetValue())
        metadata_counts = {"eligible_candidates": eligible_candidates,
                           "bdt_selected_candidates": passing_candidates,
                           "candidate_efficiency": (passing_candidates / eligible_candidates
                                                    if eligible_candidates else 0.0)}
    source_counters, counter_totals = read_source_counters(args.input)
    if not args.skip_source_counters:
        write_source_counters(args.output, counter_totals)
    selection_counts = {name: int(result.GetValue()) for name, result in booked.items()}
    if selection_counts:
        if selection_counts["events_out"] != entries:
            raise RuntimeError("Stage-2 event counter disagrees with the written tree")
        verify_stage1_entry(args.input, args.output, args.tree)
        write_selection_counters(args.output, selection_counts)
        selection_counts.update(selection_efficiencies(selection_counts))

    metadata = {
        "stage": "Stage 2 v5 RBDT attachment",
        "inputs": [str(path.resolve()) for path in args.input],
        "output": str(args.output.resolve()), "tree": args.tree,
        "input_events_written": entries,
        "source_counters_by_file": source_counters,
        "source_counter_totals": counter_totals,
        "model": str(args.model.resolve()), "model_sha256": sha256(args.model),
        "features_json": str(args.features_json.resolve()),
        "features": features,
        "feature_definitions": audit.FEATURES,
        "score_branch": "v5_bdt_score",
        "feature_columns_written": args.write_feature_columns,
        "candidate_alignment": "score and optional pass vectors follow the original lb candidate ordering (lb_mass)",
        "score_cut": args.score_cut,
        "score_cut_operator": ">",
        "analysis_candidate_counts": metadata_counts,
        "selection_counts": selection_counts,
        "selection_counts_semantics": (
            "per-file counts before/after the BDT cut (pass = score > score_cut): events_in/"
            "candidates_in are all Stage-1 events/candidates of the input; candidates_pass are "
            "candidates above the cut; events_with_pass = events with >= 1 such candidate; "
            "events_out = events written. truth_* use lb_truth_matched == 1 as an evaluation "
            "label only. The same counts are stored as TParameter<Long64_t> objects named "
            "stage2_<count> in the ROOT file, so hadd sums them."),
        "sample_id": args.sample_id,
        "candidate_weight": args.candidate_weight,
        "stage1_efficiency": args.stage1_efficiency,
        "stage2_bdt_efficiency": metadata_counts.get("candidate_efficiency"),
        "filter_events_with_passing_candidate": args.filter_events_with_passing_candidate,
        "event_filter_semantics": "keeps the event and all its original candidate vectors when any candidate passes; use v5_bdt_pass to select candidates downstream",
        "threads": args.threads,
        "training_dataset": feature_meta.get("dataset_path"),
        "training_csv": feature_meta.get("training_csv_path"),
        "candidate_parquet_procedure": "Stage-1 Snapshot candidate vectors -> flatten_v5_snapshot_to_parquet.py; its selected_features.json is the canonical feature order and transform map",
        "analysis_candidate_mode": ("truth_matched" if args.signal_truth_only else
                                    "all_candidates" if args.all_candidates else
                                    "truth_unmatched"),
    }
    metadata_path = args.output.with_suffix(args.output.suffix + ".stage2.json")
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps({"output": str(args.output), "events": entries,
                      "score_branch": "v5_bdt_score", "features": len(features),
                      "metadata": str(metadata_path)}, indent=2), flush=True)


if __name__ == "__main__":
    main()
