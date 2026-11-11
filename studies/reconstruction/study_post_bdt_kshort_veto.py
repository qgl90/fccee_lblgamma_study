#!/usr/bin/env python3
"""Study a K_S0 veto from the fitted proton track under a pion hypothesis.

This is a diagnostic applied after the frozen BDT. The reconstructed p/pi
momenta and p/pi mass determine the alternative pi/pi mass without a new fit.
Truth labels are used only for reporting signal, wrong combinations, and
inclusive-Zbb categories.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2

from evaluate_post_bdt_veto import PANELS, plot
from project_offline_bdt import SIGNAL_FACTOR, BACKGROUND_FACTOR
from train_offline_bdt import split_chunk_record, split_signal


PROTON_MASS = 0.9382720813  # Same masses as lb_candidate_builder.h, GeV.
PION_MASS = 0.13957039


def alternative_mass(frame):
    pp = frame.proton_pt.to_numpy(dtype=np.float64) * np.cosh(
        frame.proton_eta.to_numpy(dtype=np.float64))
    ppi = frame.pion_pt.to_numpy(dtype=np.float64) * np.cosh(
        frame.pion_eta.to_numpy(dtype=np.float64))
    ep = np.hypot(pp, PROTON_MASS)
    epi_proton_track = np.hypot(pp, PION_MASS)
    epi = np.hypot(ppi, PION_MASS)
    delta_energy = epi_proton_track - ep
    m2 = frame.lambda_mass.to_numpy(dtype=np.float64)**2 + \
        delta_energy * (2*(ep + epi) + delta_energy)
    if np.any(~np.isfinite(m2)) or np.any(m2 < -1e-4):
        raise ValueError("Invalid alternative pi-pi mass squared")
    return np.sqrt(np.maximum(m2, 0))


def count(frame, mask):
    selected = frame.loc[mask]
    return {"candidates": int(len(selected)),
            "events": int(selected[["source_id", "event_entry"]].drop_duplicates().shape[0])}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--projection-dir", type=Path, required=True)
    ap.add_argument("--zbb-with-truth", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=Path("config/lb_offline_selections.json"))
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    prepared = json.loads((args.prepared_dir / "summary.json").read_text())
    training = json.loads((args.model_dir / "training_summary.json").read_text())
    projection = json.loads((args.projection_dir / "projection.json").read_text())
    if prepared["scenario"] != projection["scenario"]:
        raise ValueError("Prepared sample and projection use different scenarios")
    cfg = json.loads(args.config.read_text())["kshort_veto_study"]
    cut = projection["validation_choice"]["score"]
    center = float(cfg["mass_gev"])
    windows = [float(x) for x in cfg["scan_half_windows_mev"]]
    illustration = float(cfg["illustration_half_window_mev"])
    if illustration not in windows:
        raise ValueError("Illustration window must be in the configured scan")
    signal = pd.read_parquet(args.model_dir / "scored_selected" / "signal_-1_selected.parquet")
    signal = signal.loc[signal.bdt_score >= cut].copy()
    zbb = pd.read_parquet(args.zbb_with_truth)
    zbb = zbb.loc[zbb.bdt_score >= cut].copy()
    for frame in (signal, zbb):
        frame["mass_pipi_hypothesis"] = alternative_mass(frame)
        frame["distance_to_kshort_mev"] = 1000 * abs(frame.mass_pipi_hypothesis-center)
    signal_true = signal.loc[signal.truth_matched == 1].copy()
    signal_wrong = signal.loc[signal.truth_matched != 1].copy()
    zbb_bg = zbb.loc[zbb.truth_matched != 1].copy()
    zbb_direct = zbb.loc[zbb.truth_matched == 1].copy()
    if not len(signal_true) or not len(zbb_bg):
        raise ValueError("Need surviving direct signal and Zbb background candidates")

    zbb_test_sources = {int(record["source_id"]): split_chunk_record(
        record["source_id"], i-1, training) == "test"
                        for i, record in enumerate(prepared["records"]) if i > 0}
    for frame, sample in ((signal_true, "signal"), (signal_wrong, "signal"),
                          (zbb_bg, "zbb"), (zbb_direct, "zbb")):
        frame["test_partition"] = (split_signal(frame.event_entry.to_numpy()) == "test"
                                   if sample == "signal" else
                                   frame.source_id.map(zbb_test_sources).to_numpy(dtype=bool))
    denominators = {"all": prepared["events_processed"],
                    "test": {"signal": projection["signal_generated_events_by_split"]["test"],
                             "zbb": projection["zbb_processed_events_by_split"]["test"]}}
    result = {
        "fixed_score": cut, "kshort_mass_gev": center,
        "hypothesis": "change fitted proton-track mass from proton to pion; retain fitted three-momenta",
        "proton_mass_gev": PROTON_MASS, "pion_mass_gev": PION_MASS,
        "upstream_offline_selection": prepared["scenario"],
        "upstream_partner_definition": prepared.get("pair_definition"),
        "windows_mev": windows, "illustration_half_window_mev": illustration,
        "denominators": denominators, "partitions": {},
    }
    for part in ("all", "test"):
        subsets = {
            "signal_true": signal_true.loc[signal_true.test_partition] if part == "test" else signal_true,
            "signal_wrong": signal_wrong.loc[signal_wrong.test_partition] if part == "test" else signal_wrong,
            "zbb_background": zbb_bg.loc[zbb_bg.test_partition] if part == "test" else zbb_bg,
            "zbb_direct": zbb_direct.loc[zbb_direct.test_partition] if part == "test" else zbb_direct,
        }
        ns = denominators[part]["signal"]
        nb = denominators[part]["zbb"]
        baseline = {key: count(frame, np.ones(len(frame), bool))
                    for key, frame in subsets.items()}
        rows = []
        for half_width in [0.] + windows:
            kept = {key: count(frame, frame.distance_to_kshort_mev >= half_width)
                    for key, frame in subsets.items()}
            s = SIGNAL_FACTOR * kept["signal_true"]["candidates"] / ns
            b = BACKGROUND_FACTOR * kept["zbb_background"]["candidates"] / nb
            nbg = kept["zbb_background"]["candidates"]
            bg_low = .5*chi2.ppf(.025, 2*nbg) if nbg else 0.
            bg_high = .5*chi2.ppf(.975, 2*(nbg+1))
            row = {"half_window_mev": half_width, "counts": kept,
                   "expected_signal": s, "expected_zbb_background": b,
                   "expected_zbb_95pct_poisson_interval": [
                       BACKGROUND_FACTOR*bg_low/nb,
                       BACKGROUND_FACTOR*bg_high/nb],
                   "s_over_sqrt_s_plus_b": s/np.sqrt(s+b) if s+b else None,
                   "conditional_signal_retention": kept["signal_true"]["candidates"] /
                       baseline["signal_true"]["candidates"],
                   "conditional_zbb_retention": kept["zbb_background"]["candidates"] /
                       baseline["zbb_background"]["candidates"],
                   "conditional_ks_fake_retention": (
                       int((subsets["zbb_background"].lambda_category_detailed.eq(
                           "K_S0 -> pi pi assigned as p pi") &
                           (subsets["zbb_background"].distance_to_kshort_mev >= half_width)).sum()) /
                       max(1, int(subsets["zbb_background"].lambda_category_detailed.eq(
                           "K_S0 -> pi pi assigned as p pi").sum()))),
            }
            rows.append(row)
        result["partitions"][part] = {"baseline": baseline, "scan": rows}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    signal.to_parquet(args.output_dir / "physics_post_bdt_kshort_hypothesis.parquet", index=False)
    zbb.to_parquet(args.output_dir / "zbb_post_bdt_kshort_hypothesis_with_truth.parquet", index=False)
    (args.output_dir / "kshort_veto_scan.json").write_text(json.dumps(result, indent=2) + "\n")

    # Compare the reconstructed alternative mass, with truth categories for diagnosis.
    fig, ax = plt.subplots(figsize=(10, 6))
    edges = np.linspace(.30, .75, 91)
    for frame, label, color in ((signal_true, f"True signal ({len(signal_true):,})", "#2670a8"),
                                (zbb_bg.loc[zbb_bg.lambda_category_detailed.eq(
                                    "K_S0 -> pi pi assigned as p pi")], "Zbb true K_S0 pair", "#b13d46"),
                                (zbb_bg.loc[~zbb_bg.lambda_category_detailed.eq(
                                    "K_S0 -> pi pi assigned as p pi")], "Other nonmatched Zbb", "#de9a42")):
        raw, _ = np.histogram(frame.mass_pipi_hypothesis, edges)
        ax.stairs(raw, edges, label=f"{label}: {raw.sum():,} in range", lw=2, color=color)
    ax.axvspan(center-illustration/1000, center+illustration/1000,
               color="gray", alpha=.22, label=f"Illustration: ±{illustration:g} MeV veto")
    ax.axvline(center, color="black", ls="--", lw=1)
    ax.set(xlabel=r"$m(\pi\pi)$ from fitted tracks [GeV]", ylabel="Candidates / 5 MeV",
           title="Alternative mass hypothesis after fixed BDT and raw-photon π⁰ veto")
    ax.grid(alpha=.2)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(args.output_dir / "kshort_mass_hypothesis.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for part, ax in zip(("all", "test"), axes):
        rows = result["partitions"][part]["scan"]
        xx = [row["half_window_mev"] for row in rows]
        ax.plot(xx, [row["conditional_signal_retention"] for row in rows],
                marker="o", label="True signal retention", color="#2670a8")
        ax.plot(xx, [row["conditional_zbb_retention"] for row in rows],
                marker="s", label="Nonmatched Zbb retention", color="#b13d46")
        ax.plot(xx, [row["conditional_ks_fake_retention"] for row in rows],
                marker="^", label="True K_S0 fake retention", color="#de9a42")
        ax.axvline(illustration, color="gray", ls="--")
        ax.set(xlabel="K_S0 veto half-window [MeV]", ylabel="Fraction after fixed BDT",
               ylim=(0, 1.05), title=f"{part.capitalize()} MC")
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("K_S0 alternative-mass veto scan | same frozen BDT and input events")
    fig.tight_layout()
    fig.savefig(args.output_dir / "kshort_veto_retention_scan.png", dpi=180)
    plt.close(fig)

    scenarios = (("baseline", "Before K_S0 veto"),
                 ("kshort_veto", f"Also |m(ππ)-m(K_S0)| ≥ {illustration:g} MeV"))
    for part in ("all", "test"):
        hist = {name: {sample: {panel: np.zeros(len(edges)-1, dtype=np.int64)
                               for panel, edges, _, _ in PANELS}
                       for sample in ("signal", "zbb")} for name, _ in scenarios}
        pair = (("signal", signal_true), ("zbb", zbb_bg))
        for sample, source in pair:
            table = source.loc[source.test_partition] if part == "test" else source
            for scenario, mask in (("baseline", np.ones(len(table), bool)),
                                   ("kshort_veto", table.distance_to_kshort_mev.ge(
                                       illustration).to_numpy())):
                selected = table.loc[mask]
                for panel, edges, _, _ in PANELS:
                    values = selected.lb_mass if panel in ("mass", "peak") else selected.cos_theta_p
                    hist[scenario][sample][panel] = np.histogram(
                        values[np.isfinite(values)], edges)[0]
        counts = {name: {sample: {"candidates": int(sum(hist[name][sample]["mass"])),
                                  "events": 0} for sample in ("signal", "zbb")}
                  for name, _ in scenarios}
        for scale in ("linear", "log"):
            plot(hist, counts, denominators[part], cut, part, scale,
                 args.output_dir / f"kshort_expected_overlay_{part}_{scale}.png",
                 scenarios=scenarios, headline="Post-BDT K_S0 hypothesis veto",
                 context="Λ mass ±5 MeV; raw π⁰ veto and fixed BDT retained; no retraining")
    print(json.dumps(result["partitions"]["all"]["scan"], indent=2))


if __name__ == "__main__":
    main()
