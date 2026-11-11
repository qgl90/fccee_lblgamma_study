#!/usr/bin/env python3
"""Compare all configured offline cuts on the same saved stage-1 candidates."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq


COLUMNS = ["source_id", "event_entry", "lambda_mass", "lb_mass", "truth_matched",
           "pass_pi0", "pass_eta", "pass_low_mass", "d_pi0", "d_eta", "min_pair"]


def inspect(path, cfg, counters, histograms, columns, pair_definition):
    frame = pq.read_table(path, columns=columns).to_pandas()
    if frame.empty:
        return
    sample = "signal" if path.name.startswith("signal_") else "zbb"
    direct = frame.truth_matched.to_numpy() == 1
    categories = (("direct_signal", direct), ("wrong_signal", ~direct)) if sample == "signal" else \
                 (("direct_in_zbb", direct), ("zbb_other", ~direct))
    mass = frame.lb_mass.to_numpy()
    lam = frame.lambda_mass.to_numpy()
    lo, hi = cfg["lb_mass_range_gev"]
    fit = np.isfinite(mass) & (mass >= lo) & (mass <= hi)
    pi0 = frame.pass_pi0.to_numpy()
    eta = frame.pass_eta.to_numpy()
    low = frame.pass_low_mass.to_numpy()
    for category, cat_mask in categories:
        for name, scenario in cfg["scenarios"].items():
            if scenario["veto"] != "none" and scenario.get(
                    "partner_definition", "all_raw_type22") != pair_definition:
                continue
            window = abs(lam-cfg["lambda_reference_gev"]) <= scenario["lambda_half_window_mev"]/1000.
            base = fit & np.isfinite(lam) & window
            veto = {"none": np.ones(len(frame), bool), "pi0": pi0,
                    "pi0_eta": pi0 & eta,
                    "low_mass": frame.min_pair.to_numpy() >= scenario.get(
                        "diphoton_min_gev", cfg["low_diphoton_mass_max_gev"])
                    }[scenario["veto"]]
            for cut in scenario.get("reco_cuts", []):
                values = frame[cut["column"]].to_numpy()
                passed = np.isfinite(values) & (values > -998.)
                if "min" in cut:
                    passed &= values >= cut["min"]
                if "max" in cut:
                    passed &= values <= cut["max"]
                veto &= passed
            for stage, mask in (("fit_lambda", base), ("selected", base & veto)):
                selected = cat_mask & mask
                item = counters[category][name][stage]
                item["candidates"] += int(selected.sum())
                item["events"] += int(frame.loc[selected, "event_entry"].nunique())
        reference = cat_mask & fit & (abs(lam-cfg["lambda_reference_gev"]) <= .010)
        for label, mask in (("pi0", reference & pi0),
                            ("pi0_eta", reference & pi0 & eta),
                            ("low_mass", reference & low)):
            item = counters[category]["veto_after_lambda10"][label]
            item["candidates"] += int(mask.sum())
            item["events"] += int(frame.loc[mask, "event_entry"].nunique())
        item = counters[category]["veto_after_lambda10"]["baseline"]
        item["candidates"] += int(reference.sum())
        item["events"] += int(frame.loc[reference, "event_entry"].nunique())
        for variable, bins in (("d_pi0", np.linspace(0, .2, 81)),
                               ("d_eta", np.linspace(0, .4, 81)),
                               ("min_pair", np.linspace(0, 2, 81))):
            values = frame.loc[reference, variable].to_numpy()
            values = values[np.isfinite(values)]
            histograms[category][variable] += np.histogram(values, bins)[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=Path("config/lb_offline_selections.json"))
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    cfg = json.loads(args.config.read_text())
    manifest = json.loads((args.prepared_dir / "summary.json").read_text())
    pair_definition = manifest.get("pair_definition", "all_raw_type22")
    counters = defaultdict(lambda: defaultdict(lambda: defaultdict(Counter)))
    histograms = defaultdict(lambda: {"d_pi0": np.zeros(80, dtype=np.int64),
                                      "d_eta": np.zeros(80, dtype=np.int64),
                                      "min_pair": np.zeros(80, dtype=np.int64)})
    paths = sorted(args.prepared_dir.glob("*_audit.parquet"))
    if not paths:
        raise ValueError("No prepared audit shards")
    columns = list(dict.fromkeys(COLUMNS + [cut["column"]
                                  for item in cfg["scenarios"].values()
                                  for cut in item.get("reco_cuts", [])]))
    for index, path in enumerate(paths, 1):
        inspect(path, cfg, counters, histograms, columns, pair_definition)
        if index % 50 == 0:
            print(f"Compared {index}/{len(paths)} shards", flush=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result = {cat: {name: {stage: dict(counts) for stage, counts in stages.items()}
                    for name, stages in scenarios.items()}
              for cat, scenarios in counters.items()}
    (args.output_dir / "scenario_counts.json").write_text(json.dumps({
        "prepared_dir": str(args.prepared_dir), "config": str(args.config),
        "pair_definition": pair_definition,
        "counts": result}, indent=2) + "\n")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    names = [name for name, item in cfg["scenarios"].items()
             if item["veto"] == "none" or item.get(
                 "partner_definition", "all_raw_type22") == pair_definition]
    for ax, category in zip(axes, ("direct_signal", "zbb_other")):
        base = result[category]["stage1_fit_range"]["fit_lambda"]["candidates"]
        ax.bar(range(len(names)), [result[category][name]["selected"]["candidates"] / base
                                   for name in names])
        ax.set_xticks(range(len(names)), names, rotation=35, ha="right")
        ax.set(ylabel="Candidate retention / stage-1 fit range", title=category)
    fig.tight_layout()
    fig.savefig(args.output_dir / "scenario_retention.png", dpi=160)
    plt.close(fig)
    for variable, bins, title in (("d_pi0", np.linspace(0, .2, 81), "Nearest pi0 distance [GeV]"),
                                  ("d_eta", np.linspace(0, .4, 81), "Nearest eta distance [GeV]"),
                                  ("min_pair", np.linspace(0, 2, 81), "Smallest diphoton mass [GeV]")):
        fig, ax = plt.subplots(figsize=(7, 5))
        for category in ("direct_signal", "wrong_signal", "zbb_other"):
            counts = histograms[category][variable]
            if counts.sum():
                ax.stairs(counts/counts.sum(), bins, label=category)
        ax.set(xlabel=title, ylabel="Fraction per bin")
        ax.legend()
        fig.tight_layout()
        fig.savefig(args.output_dir / f"{variable}.png", dpi=160)
        plt.close(fig)
    print(json.dumps({cat: result[cat]["veto_after_lambda10"] for cat in result}, indent=2))


if __name__ == "__main__":
    main()
