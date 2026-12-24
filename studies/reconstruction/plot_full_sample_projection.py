#!/usr/bin/env python3
"""Plot all processed, offline-selected, BDT-passing MC on expected scale.

This includes training chunks and is a presentation view. The independent
test projection remains the basis for the working-point claim.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq

from project_offline_bdt import SIGNAL_FACTOR, BACKGROUND_FACTOR


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--projection-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    prepared = json.loads((args.prepared_dir / "summary.json").read_text())
    projection = json.loads((args.projection_dir / "projection.json").read_text())
    if not projection["validation_choice"]:
        raise ValueError("Projection has no validation-selected working point")
    if prepared["scenario"] != projection["scenario"]:
        raise ValueError("Preparation and projection scenarios differ")
    cut = projection["validation_choice"]["score"]
    veto_label = {
        "lambda5_pi0": "raw-photon π⁰ veto",
        "lambda5_pi0_eta": "raw-photon π⁰+η veto",
        "lambda5_lowmass1": "every raw m(γγ) ≥ 1 GeV",
    }.get(prepared["scenario"], prepared["scenario"])
    bins_mass = np.linspace(4.7, 6.5, 55)
    bins_peak = np.linspace(5.4, 5.9, 26)
    bins_angle = np.linspace(-1, 1, 21)
    hist = {key: {name: np.zeros(len(edges)-1, dtype=np.int64)
                  for name, edges in (("mass", bins_mass), ("peak", bins_peak),
                                      ("angle", bins_angle))}
            for key in ("signal", "zbb")}
    counts = {key: {"candidates": 0, "events": 0, "peak_candidates": 0}
              for key in ("signal", "zbb")}
    columns = ["event_entry", "lb_mass", "cos_theta_p", "truth_matched", "bdt_score"]
    for record in prepared["records"]:
        key = "signal" if record["source_id"] == -1 else "zbb"
        filename = f"{key}_{record['source_id']}_selected.parquet"
        path = args.model_dir / "scored_selected" / filename
        if not path.exists():  # The scoring step omits empty selected shards.
            continue
        frame = pq.read_table(path, columns=columns).to_pandas()
        if frame.empty:
            continue
        truth = frame.truth_matched == 1 if key == "signal" else frame.truth_matched != 1
        part = frame.loc[truth & (frame.bdt_score >= cut)]
        counts[key]["candidates"] += len(part)
        counts[key]["events"] += int(part.event_entry.nunique())
        mass = part.lb_mass.to_numpy()
        angle = part.cos_theta_p.to_numpy()
        counts[key]["peak_candidates"] += int(((mass >= 5.4) & (mass <= 5.9)).sum())
        hist[key]["mass"] += np.histogram(mass[np.isfinite(mass)], bins_mass)[0]
        hist[key]["peak"] += np.histogram(mass[np.isfinite(mass)], bins_peak)[0]
        hist[key]["angle"] += np.histogram(angle[np.isfinite(angle)], bins_angle)[0]
    weights = {"signal": SIGNAL_FACTOR/prepared["events_processed"]["signal"],
               "zbb": BACKGROUND_FACTOR/prepared["events_processed"]["zbb"]}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result = {"scenario": prepared["scenario"], "bdt_cut_from_validation": cut,
              "input_events": prepared["events_processed"],
              "all_sample_counts": counts,
              "candidate_weight": weights,
              "expected_candidates": {key: counts[key]["candidates"]*weights[key]
                                      for key in counts},
              "expected_peak_candidates": {
                  key: counts[key]["peak_candidates"]*weights[key] for key in counts},
              "interpretation": "All available MC, including training partitions. Independent test projection determines the working point and its statistical interval."}
    (args.output_dir / "full_sample_counts.json").write_text(json.dumps(result, indent=2) + "\n")
    panels = (("mass", bins_mass, r"$m(\Lambda\gamma)$ [GeV]", "Full 4.7–6.5 GeV interval"),
              ("peak", bins_peak, r"$m(\Lambda\gamma)$ [GeV]", "Diagnostic 5.4–5.9 GeV"),
              ("angle", bins_angle, r"$\cos\theta_p$", "Helicity angle, full interval"))
    for scale, filename in (("log", "all_processed_expected_mass_and_angle.png"),
                            ("linear", "all_processed_expected_mass_and_angle_linear.png")):
        fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
        for ax, (name, edges, xlabel, title) in zip(axes, panels):
            for key, label, color in (("signal", "Direct Physics MC", "#2769a8"),
                                      ("zbb", "Inclusive Zbb", "#c44e52")):
                raw = hist[key][name]
                expected = raw*weights[key]
                ax.stairs(expected, edges, color=color, lw=2,
                          label=f"{label}: {expected.sum():,.0f} expected ({raw.sum():,} MC)")
                centers = (edges[:-1]+edges[1:])/2
                positive = raw > 0
                ax.errorbar(centers[positive], expected[positive],
                            yerr=np.sqrt(raw[positive])*weights[key], fmt="none",
                            color=color, alpha=.55, capsize=2)
            ax.set(xlabel=xlabel, ylabel="Expected candidates / bin", title=title,
                   yscale=scale)
            if scale == "linear":
                ax.set_ylim(bottom=0)
            ax.grid(alpha=.2)
            ax.legend(frameon=False, fontsize=8)
        fig.suptitle(f"All processed MC | Λ mass ±5 MeV + {veto_label} + "
                     f"BDT ≥ {cut:.5f} | {scale} yield scale\n"
                     f"Physics: {prepared['events_processed']['signal']:,} generated events; "
                     f"Zbb: {prepared['events_processed']['zbb']:,} processed events | "
                     "scaled to 6×10¹² Z decays", fontsize=13)
        fig.text(.5, .005, "Includes model-training partitions; use independent-test projection for inference. "
                 "Error bars show raw MC counting uncertainty.", ha="center", fontsize=9)
        fig.tight_layout(rect=(0, .035, 1, .87))
        fig.savefig(args.output_dir / filename, dpi=190)
        plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
