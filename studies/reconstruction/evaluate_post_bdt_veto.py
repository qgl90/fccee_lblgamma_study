#!/usr/bin/env python3
"""Apply extra photon vetoes after a frozen offline selection and BDT cut.

No model is retrained and no score threshold is reoptimized. Counts and
histograms are produced for all available MC and the held-out test partition.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq
from scipy.stats import chi2

from project_offline_bdt import SIGNAL_FACTOR, BACKGROUND_FACTOR
from train_offline_bdt import split_chunk_record, split_signal


PANELS = (
    ("mass", np.linspace(4.7, 6.5, 55), r"$m(\Lambda\gamma)$ [GeV]", "Full analysis interval"),
    ("peak", np.linspace(5.4, 5.9, 26), r"$m(\Lambda\gamma)$ [GeV]", "Diagnostic peak interval"),
    ("angle", np.linspace(-1, 1, 21), r"$\cos\theta_p$", "Helicity angle, full interval"),
)
SCENARIOS = (
    ("pi0_bdt", "π⁰ veto + fixed BDT"),
    ("pi0_eta_bdt", "π⁰+η veto + fixed BDT"),
    ("min_gg_1_bdt", "π⁰ veto + every m(γγ) ≥ 1 GeV + fixed BDT"),
)


def plot(hist, counts, denominators, threshold, partition, scale, out,
         scenarios=SCENARIOS, headline="Post-BDT photon veto comparison",
         context="Λ mass ±5 MeV; same π⁰-preselected model and event weights in every row"):
    weights = {"signal": SIGNAL_FACTOR/denominators["signal"],
               "zbb": BACKGROUND_FACTOR/denominators["zbb"]}
    fig, axes = plt.subplots(len(scenarios), 3,
                             figsize=(18, 4.5*len(scenarios)+1), squeeze=False)
    for row, (scenario, label) in enumerate(scenarios):
        for col, (name, edges, xlabel, title) in enumerate(PANELS):
            ax = axes[row, col]
            for sample, sample_label, color in (("signal", "Direct Physics MC", "#2769a8"),
                                                ("zbb", "Inclusive Zbb other", "#c44e52")):
                raw = hist[scenario][sample][name]
                expected = raw*weights[sample]
                ax.stairs(expected, edges, lw=2, color=color,
                          label=f"{sample_label}: {expected.sum():,.0f} ({raw.sum():,} MC)")
                centers = (edges[:-1]+edges[1:])/2
                positive = raw > 0
                ax.errorbar(centers[positive], expected[positive],
                            yerr=np.sqrt(raw[positive])*weights[sample],
                            fmt="none", color=color, alpha=.55, capsize=2)
            ax.set(xlabel=xlabel, ylabel="Expected candidates / bin",
                   title=f"{label} | {title}", yscale=scale)
            if scale == "linear":
                ax.set_ylim(bottom=0)
            ax.grid(alpha=.2)
            ax.legend(frameon=False, fontsize=8)
    fig.suptitle(f"{headline} | {partition} | fixed score ≥ {threshold:.5f}\n"
                 f"{context}",
                 fontsize=16)
    fig.text(.5, .008, "Zbb shape uncertainties are raw MC Poisson errors. "
             "The peak interval is diagnostic; projections use 4.7–6.5 GeV.",
             ha="center", fontsize=10)
    fig.tight_layout(rect=(0, .025, 1, .94))
    fig.savefig(out, dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--projection-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    prepared = json.loads((args.prepared_dir / "summary.json").read_text())
    training = json.loads((args.model_dir / "training_summary.json").read_text())
    projection = json.loads((args.projection_dir / "projection.json").read_text())
    if len({x["scenario"] for x in (prepared, training, projection)}) != 1:
        raise ValueError("Prepared sample, model, and projection use different scenarios")
    if prepared["scenario_definition"]["veto"] != "pi0":
        raise ValueError("This comparison requires a pi0-preselected model")
    choice = projection["validation_choice"]
    if not choice:
        raise ValueError("No frozen validation working point")
    threshold = choice["score"]
    partitions = ("all", "test")
    hist = {part: {scenario: {sample: {name: np.zeros(len(edges)-1, dtype=np.int64)
                                   for name, edges, _, _ in PANELS}
                               for sample in ("signal", "zbb")}
                   for scenario, _ in SCENARIOS} for part in partitions}
    counts = {part: {scenario: {sample: {"candidates": 0, "events": 0}
                                for sample in ("signal", "zbb")}
                    for scenario, _ in SCENARIOS} for part in partitions}
    columns = ["event_entry", "lb_mass", "cos_theta_p", "truth_matched",
               "bdt_score", "pass_eta", "min_pair"]
    for index, record in enumerate(prepared["records"]):
        sample = "signal" if record["source_id"] == -1 else "zbb"
        path = args.model_dir / "scored_selected" / f"{sample}_{record['source_id']}_selected.parquet"
        if not path.exists():
            continue
        table = pq.read_table(path, columns=columns)
        if not table.num_rows:
            continue
        frame = table.to_pandas()
        truth = frame.truth_matched.to_numpy() == 1
        base = (truth if sample == "signal" else ~truth) & \
            (frame.bdt_score.to_numpy() >= threshold)
        masks = {"pi0_bdt": base,
                 "pi0_eta_bdt": base & frame.pass_eta.to_numpy(),
                 "min_gg_1_bdt": base & (frame.min_pair.to_numpy() >= 1.0)}
        event = frame.event_entry.to_numpy()
        test = split_signal(event) == "test" if sample == "signal" else \
            np.full(len(frame), split_chunk_record(record["source_id"], index-1,
                                                   training) == "test", dtype=bool)
        for partition, part_mask in (("all", np.ones(len(frame), bool)), ("test", test)):
            for scenario, _ in SCENARIOS:
                selected = masks[scenario] & part_mask
                item = counts[partition][scenario][sample]
                item["candidates"] += int(selected.sum())
                item["events"] += int(np.unique(event[selected]).size)
                mass = frame.lb_mass.to_numpy()[selected]
                angle = frame.cos_theta_p.to_numpy()[selected]
                for name, edges, _, _ in PANELS:
                    values = mass if name in ("mass", "peak") else angle
                    hist[partition][scenario][sample][name] += np.histogram(
                        values[np.isfinite(values)], edges)[0]
    denominators = {
        "all": prepared["events_processed"],
        "test": {"signal": projection["signal_generated_events_by_split"]["test"],
                 "zbb": projection["zbb_processed_events_by_split"]["test"]},
    }
    result = {"source_model": str(args.model_dir / "bdt_model.json"),
              "source_projection": str(args.projection_dir / "projection.json"),
              "fixed_validation_score_cut": threshold,
              "partition_denominators": denominators,
              "scenarios": {name: label for name, label in SCENARIOS},
              "partitions": {}}
    for partition in partitions:
        result["partitions"][partition] = {}
        for scenario, _ in SCENARIOS:
            s = counts[partition][scenario]["signal"]
            b = counts[partition][scenario]["zbb"]
            ns, nb = denominators[partition]["signal"], denominators[partition]["zbb"]
            expected_s = SIGNAL_FACTOR*s["candidates"]/ns
            expected_b = BACKGROUND_FACTOR*b["candidates"]/nb
            n = b["candidates"]
            low = .5*chi2.ppf(.025, 2*n) if n else 0.
            high = .5*chi2.ppf(.975, 2*(n+1))
            result["partitions"][partition][scenario] = {
                "signal": s, "zbb": b,
                "signal_candidate_rate_per_generated_event": s["candidates"]/ns,
                "zbb_candidate_rate_per_processed_event": b["candidates"]/nb,
                "expected_signal_candidates": expected_s,
                "expected_zbb_candidates": expected_b,
                "expected_zbb_95pct_poisson_interval": [
                    BACKGROUND_FACTOR*low/nb, BACKGROUND_FACTOR*high/nb],
                "significance_raw": expected_s/np.sqrt(expected_s+expected_b)
                    if expected_s+expected_b else None,
                "raw_peak_signal_candidates": int(hist[partition][scenario]["signal"]["peak"].sum()),
                "raw_peak_zbb_candidates": int(hist[partition][scenario]["zbb"]["peak"].sum()),
            }
        baseline = result["partitions"][partition]["pi0_bdt"]
        for scenario, _ in SCENARIOS:
            item = result["partitions"][partition][scenario]
            item["conditional_signal_retention_after_fixed_bdt"] = (
                item["signal"]["candidates"]/baseline["signal"]["candidates"])
            item["conditional_zbb_retention_after_fixed_bdt"] = (
                item["zbb"]["candidates"]/baseline["zbb"]["candidates"])
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "post_bdt_veto_projection.json").write_text(json.dumps(result, indent=2) + "\n")
    for partition in partitions:
        for scale in ("linear", "log"):
            plot(hist[partition], counts[partition], denominators[partition], threshold,
                 partition, scale, args.output_dir / f"post_bdt_veto_{partition}_{scale}.png")
            plot(hist[partition], counts[partition], denominators[partition], threshold,
                 partition, scale, args.output_dir / f"post_bdt_eta_{partition}_{scale}.png",
                 scenarios=(SCENARIOS[1],))
    print(json.dumps(result["partitions"], indent=2))


if __name__ == "__main__":
    main()
