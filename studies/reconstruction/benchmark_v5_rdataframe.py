#!/usr/bin/env python3
"""Small, correctness-checked timing comparison of v5 Uproot and RDataFrame.

Run this with the Key4hep Python after sourcing external/FCCAnalyses/setup.sh.
It benchmarks a few representative candidate variables on the first N files,
not the full plot deck. No output files are written.
"""

import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time

import ROOT
import numpy as np
import uproot

from plot_v5_weighted_stage1_comparison import (
    DEFAULT_DIRS, discover_specs, file_hist, root_files,
)


def cpp_setup():
    ROOT.gInterpreter.Declare(r"""
        #include <ROOT/RVec.hxx>
        #include <cmath>
        #include <cstddef>
        #include <limits>
        using ROOT::VecOps::RVec;
        unsigned long long v5CountTruth(const RVec<int>& truth, bool matched) {
            unsigned long long out = 0;
            for (int value : truth) if ((value == 1) == matched) ++out;
            return out;
        }
        template <class T>
        RVec<double> v5Select(const RVec<T>& values, const RVec<int>& truth, bool matched) {
            RVec<double> out; out.reserve(values.size());
            for (std::size_t i=0; i<values.size() && i<truth.size(); ++i) {
                const double x = static_cast<double>(values[i]);
                if ((truth[i] == 1) == matched && std::isfinite(x) && x > -998.) out.push_back(x);
            }
            return out;
        }
        template <class T>
        RVec<double> v5SelectSlot(const RVec<T>& values, const RVec<int>& slots,
                                  const RVec<int>& truth, bool matched) {
            RVec<double> out; out.reserve(slots.size());
            for (std::size_t i=0; i<slots.size() && i<truth.size(); ++i) {
                const int j = slots[i];
                if ((truth[i] == 1) == matched && j >= 0 && static_cast<std::size_t>(j) < values.size()) {
                    const double x = static_cast<double>(values[j]);
                    if (std::isfinite(x) && x > -998.) out.push_back(x);
                }
            }
            return out;
        }
        template <class T>
        RVec<double> v5SelectSlotAbs(const RVec<T>& values, const RVec<int>& slots,
                                     const RVec<int>& truth, bool matched) {
            RVec<double> out; out.reserve(slots.size());
            for (std::size_t i=0; i<slots.size() && i<truth.size(); ++i) {
                const int j = slots[i];
                if ((truth[i] == 1) == matched && j >= 0 && static_cast<std::size_t>(j) < values.size()) {
                    const double x = std::abs(static_cast<double>(values[j]));
                    if (std::isfinite(x) && x > -998.) out.push_back(x);
                }
            }
            return out;
        }
        template <class Outer>
        RVec<double> v5SelectPairMassMetric(const Outer& masses,
                                            const RVec<int>& truth, bool matched,
                                            double reference, bool distance) {
            RVec<double> out; out.reserve(masses.size());
            for (std::size_t i=0; i<masses.size() && i<truth.size(); ++i) {
                if ((truth[i] == 1) != matched) continue;
                double best = std::numeric_limits<double>::infinity();
                for (const auto value : masses[i]) {
                    const double mass = static_cast<double>(value);
                    if (!std::isfinite(mass) || mass < 0.) continue;
                    const double metric = distance ? std::abs(mass-reference) : mass;
                    if (metric < best) best = metric;
                }
                if (std::isfinite(best)) out.push_back(best);
            }
            return out;
        }
        RVec<double> v5SelectMomentum(const RVec<float>& px, const RVec<float>& py,
                                      const RVec<float>& pz, const RVec<int>& truth,
                                      bool matched) {
            RVec<double> out; out.reserve(px.size());
            for (std::size_t i=0; i<px.size() && i<py.size() && i<pz.size() && i<truth.size(); ++i) {
                if ((truth[i] == 1) == matched) {
                    const double x = std::sqrt(px[i]*px[i] + py[i]*py[i] + pz[i]*pz[i]);
                    if (std::isfinite(x) && x > -998.) out.push_back(x);
                }
            }
            return out;
        }
        RVec<double> v5SelectPt(const RVec<float>& px, const RVec<float>& py,
                                const RVec<int>& truth, bool matched) {
            RVec<double> out; out.reserve(px.size());
            for (std::size_t i=0; i<px.size() && i<py.size() && i<truth.size(); ++i) {
                if ((truth[i] == 1) == matched) {
                    const double x = std::sqrt(px[i]*px[i] + py[i]*py[i]);
                    if (std::isfinite(x) && x > -998.) out.push_back(x);
                }
            }
            return out;
        }
        RVec<double> v5SelectEta(const RVec<float>& px, const RVec<float>& py,
                                 const RVec<float>& pz, const RVec<int>& truth,
                                 bool matched) {
            RVec<double> out; out.reserve(px.size());
            for (std::size_t i=0; i<px.size() && i<py.size() && i<pz.size() && i<truth.size(); ++i) {
                if ((truth[i] == 1) == matched) {
                    const double pt = std::sqrt(px[i]*px[i] + py[i]*py[i]);
                    const double x = pt > 0. ? std::asinh(pz[i]/pt) : NAN;
                    if (std::isfinite(x) && x > -998.) out.push_back(x);
                }
            }
            return out;
        }
        template <class T>
        RVec<double> v5SelectAbs(const RVec<T>& values, const RVec<int>& truth, bool matched) {
            RVec<double> out; out.reserve(values.size());
            for (std::size_t i=0; i<values.size() && i<truth.size(); ++i) {
                const double x = std::abs(static_cast<double>(values[i]));
                if ((truth[i] == 1) == matched && std::isfinite(x) && x > -998.) out.push_back(x);
            }
            return out;
        }
        template <class A, class B>
        RVec<double> v5SelectRatio(const RVec<A>& values, const RVec<B>& denominator,
                                   const RVec<int>& truth, bool matched) {
            RVec<double> out; out.reserve(values.size());
            for (std::size_t i=0; i<values.size() && i<denominator.size() && i<truth.size(); ++i) {
                const double x = static_cast<double>(values[i]) / static_cast<double>(denominator[i]);
                if ((truth[i] == 1) == matched && std::isfinite(x) && x > -998.) out.push_back(x);
            }
            return out;
        }
    """)


def rdf_expression(spec, matched):
    keep = "true" if matched else "false"
    transform = spec["transform"]
    if transform in ("lb_momentum", "lambda_momentum"):
        prefix = "lb" if transform == "lb_momentum" else "lb_lambda"
        return f"v5SelectMomentum({prefix}_px, {prefix}_py, {prefix}_pz, lb_truth_matched, {keep})"
    if transform in ("lb_pt", "lambda_pt", "gamma_pt"):
        prefix = {"lb_pt": "lb", "lambda_pt": "lb_lambda", "gamma_pt": "lb_photon"}[transform]
        return f"v5SelectPt({prefix}_px, {prefix}_py, lb_truth_matched, {keep})"
    if transform in ("lb_eta", "lambda_eta"):
        prefix = "lb" if transform == "lb_eta" else "lb_lambda"
        return f"v5SelectEta({prefix}_px, {prefix}_py, {prefix}_pz, lb_truth_matched, {keep})"
    if transform == "gamma_eta":
        return f"v5SelectEta(lb_photon_px, lb_photon_py, lb_photon_pz, lb_truth_matched, {keep})"
    if transform == "lambda_slot":
        return (f"v5SelectSlot({spec['branches'][0]}, lb_lambda_slot, "
                f"lb_truth_matched, {keep})")
    if transform == "lambda_slot_abs":
        return (f"v5SelectSlotAbs({spec['branches'][0]}, lb_lambda_slot, "
                f"lb_truth_matched, {keep})")
    if transform == "abs":
        return f"v5SelectAbs({spec['branches'][0]}, lb_truth_matched, {keep})"
    if transform == "energy_over_gamma":
        return (f"v5SelectRatio({spec['branches'][0]}, lb_photon_energy, "
                f"lb_truth_matched, {keep})")
    if transform in ("nearest_pi0", "nearest_eta", "min_pair_mass"):
        reference = (0.1349768 if transform == "nearest_pi0" else
                     0.547862 if transform == "nearest_eta" else 0.)
        distance = "true" if transform in ("nearest_pi0", "nearest_eta") else "false"
        return (f"v5SelectPairMassMetric({spec['branches'][0]}, lb_truth_matched, "
                f"{keep}, {reference}, {distance})")
    return f"v5Select({spec['branches'][0]}, lb_truth_matched, {keep})"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", choices=("zbb", "signal"), default="zbb")
    ap.add_argument("--input-dir", type=Path)
    ap.add_argument("--max-files", type=int, default=20)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--step-size", default="64 MB")
    args = ap.parse_args()
    if args.max_files < 1 or args.workers < 1:
        ap.error("--max-files and --workers must be positive")
    directory = args.input_dir or DEFAULT_DIRS[args.sample]
    files = root_files(args.sample, directory)[:args.max_files]
    if not files:
        ap.error(f"No ROOT chunks in {directory}")
    with uproot.open(files[0]) as root:
        available = set(root["events"].keys())
    specs = discover_specs(available)
    branches = {"lb_mass", "lb_truth_matched"}
    for spec in specs:
        branches.update(spec["branches"])
    transforms = {s["transform"] for s in specs}
    if transforms & {"lb_momentum", "lb_eta"}:
        branches.update(("lb_px", "lb_py", "lb_pz"))
    if "lb_pt" in transforms:
        branches.update(("lb_px", "lb_py"))
    if transforms & {"lambda_momentum", "lambda_eta"}:
        branches.update(("lb_lambda_px", "lb_lambda_py", "lb_lambda_pz"))
    if "lambda_pt" in transforms:
        branches.update(("lb_lambda_px", "lb_lambda_py"))
    if "gamma_pt" in transforms:
        branches.update(("lb_photon_px", "lb_photon_py"))
    if "lambda_slot" in transforms:
        branches.add("lb_lambda_slot")
    branches = sorted(branches)
    matched = args.sample == "signal"
    print(f"Sample={args.sample}; files={len(files)}; candidate variables={len(specs)}; "
          f"branches={len(branches)}; workers={args.workers}; step-size={args.step_size}",
          flush=True)
    print(f"Input glob: {directory}", flush=True)

    # Uproot reference: same per-file histogram kernel as the production plotter.
    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(lambda p: file_hist(p, args.sample, specs, branches,
                                                 args.step_size), files))
    uproot_seconds = time.monotonic() - start
    expected = {s["name"]: sum(r["hists"][s["name"]] for r in rows) for s in specs}

    # RDataFrame reference: one chain and one lazy event loop for all histograms.
    cpp_setup()
    ROOT.EnableImplicitMT(args.workers)
    chain = ROOT.TChain("events")
    for path in files:
        chain.Add(f"file://{path}")
    start = time.monotonic()
    df = ROOT.RDataFrame(chain)
    handles = {}
    for i, spec in enumerate(specs):
        column = f"v5_plot_{i}"
        df = df.Define(column, rdf_expression(spec, matched))
        edges = np.asarray(spec["edges"], dtype="float64")
        # Use explicit variable edges so adjusting the final edge by one ULP
        # does not perturb the uniform bin width. NumPy includes its last edge
        # in the final bin, while ROOT treats x == upper edge as overflow.
        rdf_edges = edges.copy()
        rdf_edges[-1] = np.nextafter(rdf_edges[-1], np.inf)
        model = (f"rdf_h_{i}", spec["label"], len(edges) - 1,
                 array("d", rdf_edges.tolist()))
        handles[spec["name"]] = df.Histo1D(model, column)
    actual = {}
    for spec in specs:
        h = handles[spec["name"]].GetValue()
        actual[spec["name"]] = np.asarray(
            [h.GetBinContent(i + 1) for i in range(h.GetNbinsX())], dtype=np.int64)
    rdf_seconds = time.monotonic() - start

    comparisons = {}
    for spec in specs:
        name = spec["name"]
        comparisons[name] = {
            "exact_bin_match": bool(np.array_equal(expected[name], actual[name])),
            "uproot_entries_in_range": int(expected[name].sum()),
            "rdf_entries_in_range": int(actual[name].sum()),
            "differing_bin_indices": np.flatnonzero(expected[name] != actual[name]).tolist(),
        }
    total_bytes = sum(Path(p).stat().st_size for p in files)
    print({
        "files": len(files), "bytes_read": total_bytes,
        "uproot_seconds": round(uproot_seconds, 3),
        "rdataframe_seconds_including_jit": round(rdf_seconds, 3),
        "uproot_files_per_second": round(len(files) / uproot_seconds, 4),
        "rdataframe_files_per_second": round(len(files) / rdf_seconds, 4),
        "speedup_rdf_over_uproot": round(uproot_seconds / rdf_seconds, 3),
        "all_histograms_match": all(x["exact_bin_match"] for x in comparisons.values()),
        "mismatches": {k: v for k, v in comparisons.items() if not v["exact_bin_match"]},
    }, flush=True)


if __name__ == "__main__":
    main()
