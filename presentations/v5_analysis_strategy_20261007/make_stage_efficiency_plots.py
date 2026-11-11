#!/usr/bin/env python3
"""Build Stage-1/Stage-2 efficiency and PHSP angular-acceptance figures.

PHSP acceptance uses direct generated Lambda_b -> Lambda gamma decays from
the unselected Delphes EDM4hep files as the denominator. Truth-matched
candidate angles provide the Stage-1 and Stage-2 numerators; sidecar counters
verify there is one matched candidate per selected truth event.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", "/tmp/rquaglia/v5_stage_efficiency/mpl")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp/rquaglia/v5_stage_efficiency/cache")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
Path(os.environ["XDG_CACHE_HOME"]).mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import ROOT
import uproot

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/reconstruction"))
from study_cos_theta_p import generated_angles  # noqa: E402

OUTPUT_BASE = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs")
STAGE0 = OUTPUT_BASE / "stage0_v5_forced_modes_1m_20261006" / "chunks"
STAGE1 = OUTPUT_BASE / "stage1_v5_forced_modes_1m_20261006"
STAGE2 = OUTPUT_BASE / "stage2_v5_bdt0p4_20261007"
SAMPLES = (
    "signal_physics", "signal_phsp", "lambda_eta", "lambda_pi0",
    "zbb", "zcc", "zss",
)
LABELS = {
    "signal_physics": r"$\Lambda_b\to\Lambda\gamma$ (Physics)",
    "signal_phsp": r"$\Lambda_b\to\Lambda\gamma$ (PHSP)",
    "lambda_eta": r"$\Lambda_b\to\Lambda\eta$",
    "lambda_pi0": r"$\Lambda_b\to\Lambda\pi^0$",
    "zbb": r"$Z\to b\bar b$", "zcc": r"$Z\to c\bar c$",
    "zss": r"$Z\to s\bar s$",
}
FORCED = SAMPLES[:4]
ANGLE_BINS = np.linspace(-1., 1., 11)

ROOT.gROOT.SetBatch(True)
ROOT.EnableThreadSafety()
ROOT.DisableImplicitMT()
ROOT.gInterpreter.Declare(r"""
#include "ROOT/RVec.hxx"
namespace v5_stage_acceptance {
using ROOT::VecOps::RVec;
RVec<float> selectedTruthAngles(const RVec<float>& angle, const RVec<int>& matched,
                                const RVec<int>& pass, bool requirePass) {
  RVec<float> out;
  for (std::size_t i=0; i<matched.size() && i<angle.size(); ++i) {
    if (matched[i]!=1 || (requirePass && (i>=pass.size() || pass[i]!=1))) continue;
    out.push_back(angle[i]);
  }
  return out;
}
}
""")


def stage_efficiency_summary():
    samples = {}
    for name in SAMPLES:
        paths = sorted((STAGE2 / name).glob("*.root.stage2.json"))
        if not paths:
            raise FileNotFoundError(f"No Stage-2 sidecars found for {name}")
        totals = {"eventsProcessed": 0, "eventsSelected": 0,
                  "events_in": 0, "events_out": 0,
                  "candidates_in": 0, "candidates_pass": 0,
                  "truth_candidates_in": 0, "truth_candidates_pass": 0}
        for path in paths:
            meta = json.loads(path.read_text())
            for key in ("eventsProcessed", "eventsSelected"):
                totals[key] += int(meta["stage1_counters"].get(key, 0))
            for key in ("events_in", "events_out", "candidates_in", "candidates_pass",
                        "truth_candidates_in", "truth_candidates_pass"):
                totals[key] += int(meta["stage2_counts"].get(key, 0))
        if totals["eventsSelected"] != totals["events_in"]:
            raise ValueError(f"{name}: Stage-1 selected events != Stage-2 input events")
        nproc = totals["eventsProcessed"]
        nsel = totals["eventsSelected"]
        samples[name] = {
            "files": len(paths), "counts": totals,
            "stage1_event_efficiency": nsel / nproc if nproc else None,
            "stage2_event_retention": totals["events_out"] / nsel if nsel else None,
            "cumulative_event_efficiency": totals["events_out"] / nproc if nproc else None,
            "stage2_candidate_retention": (totals["candidates_pass"] / totals["candidates_in"]
                                           if totals["candidates_in"] else None),
        }
    return {"stage2_dir": str(STAGE2), "score_cut": 0.4,
            "event_efficiency_definitions": {
                "stage1": "Stage-1 eventsSelected / eventsProcessed",
                "stage2": "Stage-2 events_out / Stage-1 eventsSelected",
                "cumulative": "Stage-2 events_out / eventsProcessed",
            }, "samples": samples}


def _percent(value):
    return 100. * value


def plot_event_efficiencies(summary, outdir):
    plt.style.use(hep.style.LHCb2)
    plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "axes.titlesize": 12})
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.6), gridspec_kw={"width_ratios": [1.2, 1]})
    colors = {"stage1": "#386cb0", "cumulative": "#ef8a17"}
    for ax, names, title, logy in (
            (axes[0], FORCED, "Forced signal and feed-down", False),
            (axes[1], SAMPLES[4:], "Inclusive Z backgrounds", True)):
        x = np.arange(len(names))
        width = .34
        s1 = np.array([_percent(summary["samples"][n]["stage1_event_efficiency"]) for n in names])
        total = np.array([_percent(summary["samples"][n]["cumulative_event_efficiency"]) for n in names])
        ax.bar(x - width/2, s1, width, label="Stage 1 / generated events", color=colors["stage1"])
        ax.bar(x + width/2, total, width, label=r"Stage 1 $\times$ Stage 2 / generated events", color=colors["cumulative"])
        ax.set_xticks(x, [LABELS[n] for n in names], rotation=18, ha="right")
        ax.set_title(title)
        ax.set_ylabel("Selected events / generated events (%)")
        if logy:
            ax.set_yscale("log")
            ax.set_ylim(.0005, 1.)
        else:
            ax.set_ylim(0, 65)
        for i, name in enumerate(names):
            retention = _percent(summary["samples"][name]["stage2_event_retention"])
            y = max(s1[i], total[i])
            if logy:
                y *= 1.25
            else:
                y += max(1.0, y * .035)
            ax.text(i, y, rf"$\epsilon_2={retention:.2g}\%$", ha="center", va="bottom", fontsize=8)
        ax.grid(axis="y", alpha=.22)
    axes[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.18), ncol=1, fontsize=8)
    fig.suptitle(r"Stage-1 selection and Stage-2 BDT filter ($\mathrm{BDT}>0.4$)", y=1.02)
    fig.tight_layout()
    path = outdir / "stage1_stage2_event_efficiency.png"
    fig.savefig(path, dpi=190, bbox_inches="tight")
    plt.close(fig)
    return path


def candidate_truth_angles(path: Path, stage2: bool = False):
    df = ROOT.RDataFrame("events", str(path))
    names = {str(n) for n in df.GetColumnNames()}
    required = {"lb_truth_cos_theta_p", "lb_truth_matched"}
    if stage2:
        required.add("v5_bdt_pass")
    missing = required - names
    if missing:
        raise KeyError(f"{path}: missing truth-angle columns {sorted(missing)}")
    passed = "v5_bdt_pass" if stage2 else "ROOT::VecOps::RVec<int>{}"
    expr = ("v5_stage_acceptance::selectedTruthAngles(lb_truth_cos_theta_p, "
            f"lb_truth_matched, {passed}, {'true' if stage2 else 'false'})")
    rows = df.Define("v5_selected_truth_angles", expr).Take["ROOT::VecOps::RVec<float>"](
        "v5_selected_truth_angles").GetValue()
    return [float(angle) for event_angles in rows for angle in event_angles]


def _cached_copy(source: Path, workdir: Path) -> Path:
    target = workdir / source.name
    shutil.copyfile(source, target)
    return target


def phsp_chunk_triplet(generator: Path):
    stem = generator.stem
    s1 = STAGE1 / stem / "chunk_0.root"
    s2 = STAGE2 / "signal_phsp" / f"{stem}__chunk_0.root"
    if not s1.is_file() or not s2.is_file():
        raise FileNotFoundError(f"Missing PHSP Stage-1/2 tuple for {generator.name}")
    with tempfile.TemporaryDirectory(prefix="v5_acc_", dir="/tmp") as scratch:
        scratch = Path(scratch)
        local_generator = _cached_copy(generator, scratch)
        local_s1 = _cached_copy(s1, scratch)
        local_s2 = _cached_copy(s2, scratch)
        with uproot.open(local_generator) as f:
            n_events = f["events"].num_entries
        generated = [float(row[3]) for row in generated_angles(local_generator, n_events)]
        stage1_angles = candidate_truth_angles(local_s1)
        stage2_angles = candidate_truth_angles(local_s2, stage2=True)
    sidecar = json.loads(Path(str(s2) + ".stage2.json").read_text())["stage2_counts"]
    if len(stage1_angles) != sidecar["truth_candidates_in"]:
        raise ValueError(f"{generator.name}: Stage-1 truth-angle count differs from sidecar")
    if len(stage2_angles) != sidecar["truth_candidates_pass"]:
        raise ValueError(f"{generator.name}: Stage-2 truth-angle count differs from sidecar")
    if sidecar["truth_candidates_in"] != sidecar["truth_events_in"]:
        raise ValueError(f"{generator.name}: multiple truth candidates in a Stage-1 event")
    if sidecar["truth_candidates_pass"] != sidecar["truth_events_pass"]:
        raise ValueError(f"{generator.name}: multiple passing truth candidates in a Stage-2 event")
    return generated, stage1_angles, stage2_angles


def phsp_acceptance(outdir, workers=4):
    generators = sorted(STAGE0.glob("Lb2LambdaGamma_nev1000000_chunk*_IDEA_edm4hep.root"))
    if len(generators) != 100:
        raise ValueError(f"Expected 100 PHSP Delphes files, found {len(generators)}")
    generated_angles_all = []
    stage1_angles = []
    stage2_angles = []
    processed = 0
    if workers == 1:
        results = ((p, phsp_chunk_triplet(p)) for p in generators)
        for i, (path, (generated, s1, s2)) in enumerate(results, start=1):
            generated_angles_all.extend(generated)
            stage1_angles.extend(s1)
            stage2_angles.extend(s2)
            processed += 1
            if i % 10 == 0 or i == len(generators):
                print(f"PHSP angular inputs: {i}/{len(generators)} chunks", flush=True)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(phsp_chunk_triplet, p): p for p in generators}
            for i, future in enumerate(as_completed(futures), start=1):
                path = futures[future]
                generated, s1, s2 = future.result()
                generated_angles_all.extend(generated)
                stage1_angles.extend(s1)
                stage2_angles.extend(s2)
                processed += 1
                if i % 10 == 0 or i == len(generators):
                    print(f"PHSP angular inputs: {i}/{len(generators)} chunks", flush=True)

    def hist(values):
        return np.histogram(np.asarray(values), ANGLE_BINS)[0]

    den, n1, n2 = hist(generated_angles_all), hist(stage1_angles), hist(stage2_angles)
    if np.any(n1 > den) or np.any(n2 > n1):
        raise ValueError("PHSP selected decays exceed generated decays in at least one bin")
    eff1 = np.divide(n1, den, out=np.zeros(den.size, dtype=float), where=den > 0)
    eff2 = np.divide(n2, den, out=np.zeros(den.size, dtype=float), where=den > 0)
    err1 = np.sqrt(np.divide(eff1 * (1 - eff1), den, out=np.zeros_like(eff1), where=den > 0))
    err2 = np.sqrt(np.divide(eff2 * (1 - eff2), den, out=np.zeros_like(eff2), where=den > 0))
    centers = (ANGLE_BINS[:-1] + ANGLE_BINS[1:]) / 2
    fig, ax = plt.subplots(figsize=(8.8, 5.5))
    ax.errorbar(centers, eff1, xerr=np.diff(ANGLE_BINS)/2, yerr=err1,
                fmt="o-", capsize=2, color="#386cb0", label="Stage 1 / generated")
    ax.errorbar(centers, eff2, xerr=np.diff(ANGLE_BINS)/2, yerr=err2,
                fmt="s-", capsize=2, color="#ef8a17", label=r"Stage 1 + BDT $>0.4$ / generated")
    ax.set(xlim=(-1, 1), ylim=(0, 1), xlabel=r"Generated $\cos\theta_p$",
           ylabel="Unique truth-matched decays / generated decays",
           title=r"PHSP angular acceptance: Delphes denominator, v5 Stage 1 and Stage 2")
    ax.grid(alpha=.22)
    ax.legend(frameon=False, loc="upper center")
    ax.text(.02, .04,
            f"Generated direct decays: {len(generated_angles_all):,}\n"
            f"Stage 1: {len(stage1_angles):,} ({len(stage1_angles)/len(generated_angles_all):.1%})\n"
            f"Stage 2: {len(stage2_angles):,} ({len(stage2_angles)/len(generated_angles_all):.1%})",
            transform=ax.transAxes, va="bottom", fontsize=9,
            bbox={"facecolor": "white", "edgecolor": "0.8", "alpha": .9})
    fig.tight_layout()
    plot_path = outdir / "phsp_costhetap_stage1_stage2_acceptance.png"
    fig.savefig(plot_path, dpi=190)
    plt.close(fig)

    rows = []
    for i, (lo, hi) in enumerate(zip(ANGLE_BINS[:-1], ANGLE_BINS[1:])):
        rows.append({"cos_theta_p_low": float(lo), "cos_theta_p_high": float(hi),
                     "generated_decays": int(den[i]), "stage1_unique_decays": int(n1[i]),
                     "stage2_unique_decays": int(n2[i]), "stage1_efficiency": float(eff1[i]),
                     "stage2_cumulative_efficiency": float(eff2[i]),
                     "stage2_conditional_efficiency": float(n2[i]/n1[i]) if n1[i] else None})
    result = {"generator_input": str(STAGE0), "denominator": "All direct Lambda_b/anti-Lambda_b -> Lambda0(p pi) gamma decays in the unselected Delphes PHSP events",
              "stage1_definition": "Unique fully truth-matched candidates in the Stage-1 tuple, matched by event_entry and charge; more than one same-charge direct decay in an event is rejected",
              "stage2_definition": "Unique Stage-1 truth-matched decays with v5_bdt_pass == 1 at BDT score > 0.4",
              "generator_chunks": len(generators), "generated_events": len(generators)*10000,
              "generated_direct_decays": len(generated_angles_all), "stage1_unique_decays": len(stage1_angles),
              "stage2_unique_decays": len(stage2_angles), "score_cut": .4,
              "overall_stage1_efficiency": len(stage1_angles)/len(generated_angles_all),
              "overall_stage2_cumulative_efficiency": len(stage2_angles)/len(generated_angles_all),
              "bin_edges": ANGLE_BINS.tolist(), "bins": rows}
    (outdir / "phsp_costhetap_stage1_stage2_acceptance.json").write_text(json.dumps(result, indent=2)+"\n")
    return plot_path, result


def plot_signal_breakdown(summary, outdir):
    """Show full-sample event retention for signal and feed-down modes."""
    modes = FORCED
    s1, s2 = [], []
    counts_by_mode = {}
    for name in modes:
        row = summary["samples"][name]
        count = row["counts"]
        s1.append(row["stage1_event_efficiency"])
        s2.append(row["cumulative_event_efficiency"])
        counts_by_mode[name] = {
            "generated_events": count["eventsProcessed"],
            "stage1_selected_events": count["eventsSelected"],
            "stage2_output_events": count["events_out"],
            "stage1_event_efficiency": row["stage1_event_efficiency"],
            "stage2_conditional_event_efficiency": row["stage2_event_retention"],
            "stage2_cumulative_event_efficiency": row["cumulative_event_efficiency"],
        }
    x = np.arange(len(modes))
    fig, ax = plt.subplots(figsize=(9.2, 5.0))
    width = .34
    ax.bar(x-width/2, np.array(s1)*100, width, color="#386cb0", label="Stage 1 / generated events")
    ax.bar(x+width/2, np.array(s2)*100, width, color="#ef8a17", label=r"Stage 1 + BDT $>0.4$ / generated events")
    ax.set_xticks(x, ["Physics\n(HELAMP)", "PHSP", r"$\Lambda\eta$", r"$\Lambda\pi^0$"])
    ax.set_ylabel("Events selected / generated events (%)")
    ax.set_ylim(0, max(np.array(s1)*100)*1.25)
    ax.set_title("Full-sample Stage-1 event efficiency and Stage-2 retention")
    for i, name in enumerate(modes):
        ax.text(i, max(s1[i], s2[i])*100 + .8,
                rf"$\epsilon_2={100*summary['samples'][name]['stage2_event_retention']:.3g}\%$",
                ha="center", va="bottom", fontsize=8)
    ax.grid(axis="y", alpha=.22)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    path = outdir / "signal_gamma_efficiency_stage1_stage2.png"
    fig.savefig(path, dpi=190)
    plt.close(fig)
    metrics_path = outdir / "signal_gamma_efficiency_stage1_stage2.json"
    metrics_path.write_text(json.dumps({"definition": "Event-level efficiency: eventsSelected / eventsProcessed at Stage 1; cumulative Stage 2: events_out / eventsProcessed. The eta and pi0 samples are forced feed-down controls.", "score_cut": 0.4, "samples": counts_by_mode}, indent=2)+"\n")
    return path, metrics_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "figures")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--skip-signal-truth-breakdown", action="store_true",
                        help="omit the Physics-vs-PHSP per-generated-decay signal plot")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = stage_efficiency_summary()
    (args.output_dir / "stage1_stage2_efficiency_summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print("event efficiency plot:", plot_event_efficiencies(summary, args.output_dir), flush=True)
    phsp_plot, phsp_result = phsp_acceptance(args.output_dir, args.workers)
    print("PHSP angular acceptance:", phsp_plot, flush=True)
    if not args.skip_signal_truth_breakdown:
        signal_plot, signal_metrics = plot_signal_breakdown(summary, args.output_dir)
        print("signal decay efficiency plot:", signal_plot, flush=True)
        print("signal decay efficiency counts:", signal_metrics, flush=True)
    print(json.dumps({k: {"stage1": v["stage1_event_efficiency"],
                          "stage2": v["stage2_event_retention"],
                          "cumulative": v["cumulative_event_efficiency"]}
                      for k, v in summary["samples"].items()}, indent=2))


if __name__ == "__main__":
    main()
