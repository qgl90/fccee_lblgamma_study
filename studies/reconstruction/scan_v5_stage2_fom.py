#!/usr/bin/env python3
"""BDT-score scan of S/sqrt(S + B_bb + B_cc + B_ss) on the v5 Stage-2 outputs.

Expected yields are candidate counts for N_Z Z decays (v5_stage2_tables
weights, which fold in the Stage-1 and Stage-2 efficiencies), counted in the
signal window of m(p pi gamma). The score is chosen on the validation
partition (v5_bdt_split == 1) and quoted on the independent test partition
(== 2); each partition is scaled to the full sample by its event fraction.
Signal = truth-matched HELAMP candidates; Zbb/Zcc/Zss = non-matched candidates.

When a background species has fewer than --floor-events raw MC candidates
left (default 3.0, the 95% CL Poisson upper limit for zero observed), its
expectation is replaced by floor x (weight / fraction), a constant upper-limit
estimate; the conservative FoM uses this, the central FoM the raw counts.

Selection scenarios (all on top of Stage 2, E(Lb) >= 10.5 GeV, 4.7-6.5 GeV):
  baseline            fitted |m(p pi) - m_Lambda| <= 12.5 MeV (Stage 1 window)
  lambda3             <= 3 MeV
  lambda3_arm_narrow  <= 3 MeV + v3 legacy Armenteros K0S veto box
  lambda3_arm_broad   <= 3 MeV + v3 broad Armenteros K0S veto box
The pi0/eta vetoes are not applied; Lambda eta / Lambda pi0 feed-down (forced
samples, never seen by the BDT, all events used) is reported and drawn but is
not part of the optimised FoM.
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import armenteros  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

plt.rcParams.update({"font.size": 11, "axes.labelsize": 12, "legend.fontsize": 9})
REPO = Path(__file__).resolve().parents[2]
BG = ("zbb", "zcc", "zss")
FEED = ("lambda_eta", "lambda_pi0")
COLORS = {"zbb": "#4a6fa5", "zcc": "#9b7fc4", "zss": "#53a77a", "lambda_eta": "#e3a33b",
          "lambda_pi0": "#8c564b", "signal": "#c0392b"}
LABELS = {"zbb": r"$Z\to b\bar b$", "zcc": r"$Z\to c\bar c$", "zss": r"$Z\to s\bar s$",
          "lambda_eta": r"$\Lambda_b\to\Lambda\eta(\gamma\gamma)$",
          "lambda_pi0": r"$\Lambda_b\to\Lambda\pi^0(\gamma\gamma)$", "signal": r"$\Lambda_b\to\Lambda\gamma$"}
BOXES = {"narrow": json.loads((REPO / "config/lb_armenteros_study.json").read_text())["veto_box"],
         "broad": {"abs_alpha_min": 0.67, "abs_alpha_max": 0.78, "qt_min_gev": 0.075, "qt_max_gev": 0.12}}
OFFLINE = json.loads((REPO / "config/lb_offline_selections.json").read_text())
VETO_WINDOWS = {"pi0": OFFLINE["pi0_half_window_mev"] / 1000., "eta": OFFLINE["eta_half_window_mev"] / 1000.}
# name -> (fitted Lambda half window [GeV], Armenteros box, photon-pair vetoes)
SCENARIOS = {"baseline": (0.0125, None, ()), "lambda3": (0.003, None, ()),
             "lambda3_arm_narrow": (0.003, "narrow", ()), "lambda3_arm_broad": (0.003, "broad", ()),
             "lambda3_arm_narrow_pi0": (0.003, "narrow", ("pi0",)),
             "lambda3_arm_narrow_pi0eta": (0.003, "narrow", ("pi0", "eta"))}
THRESHOLDS = np.unique(np.concatenate([np.arange(0.40, 0.95, 0.05), 1 - np.logspace(-1, -5, 81)]))


def selected(frame, scenario):
    half, box, vetoes = SCENARIOS[scenario]
    keep = np.array(tables.offline_region(frame, lambda_half_window=half).to_numpy(), dtype=bool)
    if box:
        keep &= armenteros.passes_veto_box(frame.arm_alpha.to_numpy(), frame.arm_qt.to_numpy(), **BOXES[box])
    # Photon-pair vetoes (same-hemisphere, all type-22 partners); no partner -> passes.
    for veto in vetoes:
        keep &= frame[f"d_{veto}_all"].to_numpy() > VETO_WINDOWS[veto]
    return keep


def yields(frames, info, scenario, window, thresholds, split, floor):
    """Expected candidates per threshold for one partition (split=None: all events)."""
    out = {}
    for name, f in frames.items():
        mask = selected(f, scenario) & f.lb_mass.between(*window).to_numpy()
        if name == "signal":
            mask &= (f.lb_truth_matched == 1).to_numpy()
        elif name in BG:
            mask &= (f.lb_truth_matched != 1).to_numpy()
        if name in tables.TRAINED and split is not None:
            mask &= (f.v5_bdt_split == split).to_numpy()
            frac = info[name]["split_fraction"][str(split)]
        else:
            frac = 1.0
        score = f.v5_bdt_score.to_numpy()[mask]
        w = f.weight.to_numpy()[mask] / frac
        order = np.argsort(score)
        score, w = score[order], w[order]
        cum_w = np.concatenate([np.cumsum(w[::-1])[::-1], [0.]])
        idx = np.searchsorted(score, thresholds, side="right")
        n = len(score) - idx
        unit = (f.weight.iloc[0] / frac) if len(f) else 0.
        out[name] = {"expected": cum_w[idx], "raw": n, "unit_weight": unit,
                     "conservative": np.maximum(cum_w[idx], floor * unit) if name in BG else cum_w[idx]}
    return out


def fom(y):
    s = y["signal"]["expected"]
    b_c = sum(y[k]["expected"] for k in BG)
    b_u = sum(y[k]["conservative"] for k in BG)
    with np.errstate(divide="ignore", invalid="ignore"):
        return s / np.sqrt(s + b_c), s / np.sqrt(s + b_u)


def stacked(ax, frames, info, scenario, cut, var, bins, window, include_feed, log, title):
    bottom = np.zeros(len(bins) - 1)
    order = list(BG) + (list(FEED) if include_feed else []) + ["signal"]
    for name in order:
        f = frames[name]
        mask = selected(f, scenario) & (f.v5_bdt_score > cut).to_numpy()
        if var == "lb_cos_theta_p":
            mask &= f.lb_mass.between(*window).to_numpy()
        if name == "signal":
            mask &= (f.lb_truth_matched == 1).to_numpy()
        elif name in BG:
            mask &= (f.lb_truth_matched != 1).to_numpy()
        frac = 1.0
        if name in tables.TRAINED:
            mask &= (f.v5_bdt_split == 2).to_numpy()
            frac = info[name]["split_fraction"]["2"]
        x = f[var].to_numpy()[mask]
        h, _ = np.histogram(x, bins, weights=f.weight.to_numpy()[mask] / frac)
        ax.stairs(h + bottom, bins, baseline=bottom, fill=True, alpha=.85, color=COLORS[name],
                  label=f"{LABELS[name]}  ({h.sum():.3g}; {mask.sum()} MC)")
        bottom = bottom + h
    if var == "lb_mass":
        for edge in window:
            ax.axvline(edge, color="0.3", ls=":", lw=1)
        ax.set_xlabel(r"$m(p\pi\gamma)$ [GeV]")
    else:
        ax.set_xlabel(r"$\cos\theta_p$" + f"  ({window[0]}–{window[1]} GeV)")
    width = bins[1] - bins[0]
    ax.set_ylabel(f"Expected candidates / {width:.3g}" + (" GeV" if var == "lb_mass" else ""))
    if log:
        ax.set_yscale("log")
        ax.set_ylim(bottom=max(1., ax.get_ylim()[0]))
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0.)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--stage2-dir", type=Path, default=tables.STAGE2)
    ap.add_argument("--window", type=float, nargs=2, default=None,
                    help="signal window in GeV; default from config/v3_pseudoscalar_branching_scenarios.json")
    ap.add_argument("--floor-events", type=float, default=3.0)
    ap.add_argument("--max-files", type=int, default=0)
    ap.add_argument("--workers", type=int, default=32, help="processes for reading the Stage-2 files")
    ap.add_argument("--cache-dir", type=Path, default=Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables"),
                    help="Parquet cache of the loaded tables, reused while the Stage-2 file list is unchanged")
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    window = tuple(args.window or json.loads(
        (REPO / "config/v3_pseudoscalar_branching_scenarios.json").read_text())["signal_mass_window_gev"])
    frames, info = {}, {}
    for name in ("signal",) + BG + FEED:
        frames[name], info[name] = tables.load_sample(name, args.stage2_dir, args.max_files,
                                                      args.workers, args.cache_dir)
        print(f"[load] {name}: {info[name]['files']} files, {len(frames[name]):,} candidates", flush=True)
    num, norm_cfg = tables.weights_per_generated_event()
    result = {"window_gev": window, "floor_events": args.floor_events, "samples": info,
              "normalisation_numerators": num, "scenarios": {}}
    summary_rows = []
    for scenario in SCENARIOS:
        val = yields(frames, info, scenario, window, THRESHOLDS, 1, args.floor_events)
        test = yields(frames, info, scenario, window, THRESHOLDS, 2, args.floor_events)
        feed = yields({k: frames[k] for k in FEED}, info, scenario, window, THRESHOLDS, None, 0.)
        f_val_c, f_val_u = fom(val)
        f_test_c, f_test_u = fom(test)
        best = int(np.nanargmax(f_val_u))
        cut = float(THRESHOLDS[best])
        at = lambda y, k, key: float(y[k][key][best])  # noqa: E731
        point = {"score_cut": cut, "validation_fom_conservative": float(f_val_u[best]),
                 "test_fom_conservative": float(f_test_u[best]), "test_fom_central": float(f_test_c[best]),
                 "test": {k: {"expected": at(test, k, "expected"), "conservative": at(test, k, "conservative"),
                              "raw": int(test[k]["raw"][best])} for k in ("signal",) + BG},
                 "feed_down_all_events": {k: {"expected": at(feed, k, "expected"), "raw": int(feed[k]["raw"][best])}
                                          for k in FEED},
                 "signal_efficiency_per_generated_decay": at(test, "signal", "expected") / num["signal"]}
        b_all = sum(point["test"][k]["conservative"] for k in BG) + sum(
            point["feed_down_all_events"][k]["expected"] for k in FEED)
        point["test_fom_conservative_with_feeddown"] = point["test"]["signal"]["expected"] / np.sqrt(
            point["test"]["signal"]["expected"] + b_all)
        result["scenarios"][scenario] = {
            "definition": {"lambda_half_window_gev": SCENARIOS[scenario][0],
                           "armenteros_veto": BOXES.get(SCENARIOS[scenario][1]),
                           "photon_pair_vetoes_gev": {v: VETO_WINDOWS[v] for v in SCENARIOS[scenario][2]}},
            "chosen_on_validation": point,
            "scan": {"thresholds": THRESHOLDS.tolist(),
                     "validation_fom_conservative": f_val_u.tolist(), "test_fom_conservative": f_test_u.tolist(),
                     "test_fom_central": f_test_c.tolist(),
                     "test": {k: {"expected": test[k]["expected"].tolist(), "raw": test[k]["raw"].tolist()}
                              for k in ("signal",) + BG}}}
        t = point["test"]
        summary_rows.append(
            f"| {scenario} | {cut:.5f} | {t['signal']['expected']:.4g} | "
            + " | ".join(f"{t[k]['conservative']:.3g} ({t[k]['raw']})" for k in BG)
            + f" | {point['feed_down_all_events']['lambda_eta']['expected']:.3g} | "
              f"{point['feed_down_all_events']['lambda_pi0']['expected']:.3g} | "
              f"{100 * point['signal_efficiency_per_generated_decay']:.1f}% | "
              f"{point['validation_fom_conservative']:.1f} | {point['test_fom_conservative']:.1f} | "
              f"{point['test_fom_central']:.1f} | {point['test_fom_conservative_with_feeddown']:.1f} |")
        print(summary_rows[-1], flush=True)

        # Scan plot.
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.2, 7.5), sharex=True)
        x = 1 - THRESHOLDS
        a1.plot(x, f_val_u, color="black", label="validation, conservative B (choice)")
        a1.plot(x, f_test_u, color="#c0392b", label="test, conservative B")
        a1.plot(x, f_test_c, color="#c0392b", ls="--", label="test, central B")
        a1.axvline(1 - cut, color="0.5", ls=":")
        a1.set(ylabel=r"$S/\sqrt{S+B_{bb}+B_{cc}+B_{ss}}$", title=f"{scenario}: window {window[0]}–{window[1]} GeV")
        a1.legend(frameon=False)
        for k in ("signal",) + BG:
            a2.plot(x, test[k]["conservative"], color=COLORS[k], label=LABELS[k] + " (test)")
            if k in BG:
                a2.plot(x, test[k]["expected"], color=COLORS[k], ls=":", lw=1)
        a2.axvline(1 - cut, color="0.5", ls=":")
        a2.set(xscale="log", yscale="log", xlabel="1 − BDT score cut", ylabel="Expected candidates in window",
               xlim=(0.6, 1e-5))
        a2.legend(frameon=False, fontsize=8)
        fig.tight_layout(); fig.savefig(args.output_dir / f"{scenario}_scan.png", dpi=160); plt.close(fig)

        # Mass and angle at the chosen cut, without and with the feed-down modes.
        for include_feed in (False, True):
            tag = "with_feeddown" if include_feed else "zqq_only"
            for log in (False, True):
                fig, ax = plt.subplots(figsize=(10.5, 5))
                stacked(ax, frames, info, scenario, cut, "lb_mass", np.linspace(4.7, 6.5, 37), window,
                        include_feed, log, f"{scenario}, score > {cut:.5f}; test partition scaled to $N_Z$")
                fig.tight_layout()
                fig.savefig(args.output_dir / f"{scenario}_mass_{tag}{'_log' if log else ''}.png", dpi=160)
                plt.close(fig)
            fig, ax = plt.subplots(figsize=(10.5, 5))
            stacked(ax, frames, info, scenario, cut, "lb_cos_theta_p", np.linspace(-1, 1, 21), window,
                    include_feed, False, f"{scenario}, score > {cut:.5f}; test partition scaled to $N_Z$")
            fig.tight_layout(); fig.savefig(args.output_dir / f"{scenario}_costhetap_{tag}.png", dpi=160)
            plt.close(fig)

    # Cutflow on the test partition at the score chosen for the best scenario.
    best_name = "lambda3_arm_narrow"  # PI-chosen selection; the cutflow is evaluated at its score
    best_cut = result["scenarios"][best_name]["chosen_on_validation"]["score_cut"]
    steps = [("Stage 2 (score > 0.4), offline region, window", "baseline", np.array([0.4])),
             (f"+ BDT score > {best_cut:.5f}", "baseline", np.array([best_cut])),
             ("+ fitted |m(pπ) − m_Λ| ≤ 3 MeV", "lambda3", np.array([best_cut])),
             ("+ narrow Armenteros K0S veto", "lambda3_arm_narrow", np.array([best_cut])),
             ("+ π0 veto (|m(γγ)−mπ0| > 20 MeV)", "lambda3_arm_narrow_pi0", np.array([best_cut])),
             ("+ η veto (|m(γγ)−mη| > 50 MeV)", "lambda3_arm_narrow_pi0eta", np.array([best_cut])),
             ("(alternative) broad Armenteros K0S veto", "lambda3_arm_broad", np.array([best_cut]))]
    cutflow = []
    for label, scen, thr in steps:
        y = yields(frames, info, scen, window, thr, 2, args.floor_events)
        yf = yields({k: frames[k] for k in FEED}, info, scen, window, thr, None, 0.)
        row = {"step": label, "scenario": scen, "score_cut": float(thr[0])}
        for k in ("signal",) + BG:
            row[k] = {"expected": float(y[k]["expected"][0]), "conservative": float(y[k]["conservative"][0]),
                      "raw": int(y[k]["raw"][0])}
        for k in FEED:
            row[k] = {"expected": float(yf[k]["expected"][0]), "raw": int(yf[k]["raw"][0])}
        sc = row["signal"]["expected"]
        bc = sum(row[k]["conservative"] for k in BG)
        row["fom_conservative"] = sc / np.sqrt(sc + bc)
        row["fom_conservative_with_feeddown"] = sc / np.sqrt(sc + bc + sum(row[k]["expected"] for k in FEED))
        cutflow.append(row)
    result["test_cutflow"] = cutflow
    lines = ["| Step | S | Zbb (raw) | Zcc (raw) | Zss (raw) | Λη | Λπ⁰ | FoM | FoM incl. feed-down |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in cutflow:
        lines.append(f"| {r['step']} | {r['signal']['expected']:.4g} | "
                     + " | ".join(f"{r[k]['conservative']:.3g} ({r[k]['raw']})" for k in BG)
                     + f" | {r['lambda_eta']['expected']:.3g} | {r['lambda_pi0']['expected']:.3g} | "
                       f"{r['fom_conservative']:.1f} | {r['fom_conservative_with_feeddown']:.1f} |")
    (args.output_dir / "cutflow_test.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    header = ("| Scenario | Score cut | S | Zbb (raw) | Zcc (raw) | Zss (raw) | Λη | Λπ⁰ | ε_sig/decay "
              "| FoM val | FoM test | FoM test central | FoM test incl. Λη+Λπ⁰ |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    (args.output_dir / "fom_summary.md").write_text(header + "\n" + "\n".join(summary_rows) + "\n")
    (args.output_dir / "fom_scan.json").write_text(json.dumps(result, indent=1, default=float) + "\n")
    print(header); print("\n".join(summary_rows))


if __name__ == "__main__":
    main()
