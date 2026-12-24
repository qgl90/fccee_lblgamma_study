#!/usr/bin/env python3
"""Talk figures for Stage 1 efficiencies, signal losses and the signal photon response.

Redrawn with talk_style from frozen outputs (numbers are read, not recomputed):
  v5_signal_loss_audit.png                    <- v5_analysis_strategy_20261007/v5_signal_loss_audit_10000.json
  v5_signal_losses_vs_lambda_decay_distance.png <- outputs/plots/reconstruction/v5_signal_cutflow_physics_chunk0_10000/
                                                 signal_losses_vs_lambda_decay_distance.json
  stage1_stage2_event_efficiency.png          <- v5_analysis_strategy_20261007/figures/stage1_stage2_efficiency_summary.json
  signal_gamma_efficiency_stage1_stage2.png   <- .../figures/signal_gamma_efficiency_stage1_stage2.json
  phsp_costhetap_stage1_stage2_acceptance.png <- .../figures/phsp_costhetap_stage1_stage2_acceptance.json
  signal_photon_energy_resolution.png         <- 20 v5 Stage-2 signal_physics files, same selection and core fit as
                                                 studies/reconstruction/plot_v5_signal_photon_response.py
                                                 (arrays cached in /tmp/rquaglia/fccee_lblgamma_study/talk_plot_cache/)

Usage: myenv/run python presentations/v5_sensitivity_talk_20261007/plots/fig_stage1.py [--only NAME ...]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import glob
import json
from pathlib import Path
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import talk_style as ts  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

warnings.filterwarnings("ignore", message=".*tight_layout.*")

WORK = ts.TALK.parent / "v5_analysis_strategy_20261007"
AUDIT = WORK / "v5_signal_loss_audit_10000.json"
RADIUS = ts.REPO / "outputs/plots/reconstruction/v5_signal_cutflow_physics_chunk0_10000/signal_losses_vs_lambda_decay_distance.json"
EFF = WORK / "figures/stage1_stage2_efficiency_summary.json"
GAMMA_EFF = WORK / "figures/signal_gamma_efficiency_stage1_stage2.json"
PHSP_ACC = WORK / "figures/phsp_costhetap_stage1_stage2_acceptance.json"
PHOTON_JSON = ts.REPO / "outputs/plots/stage2_v5_signal_photon_response_20261007/signal_photon_energy_resolution.json"
CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/talk_plot_cache")

SAMPLE_KEY = {"signal_physics": "signal", "signal_phsp": "phsp", "lambda_pi0": "lambda_pi0",
              "lambda_eta": "lambda_eta", "zbb": "zbb", "zcc": "zcc", "zss": "zss"}
SAMPLE_LABEL = {"signal_physics": r"$\Lambda_b\to\Lambda\gamma$" "\n(HELAMP)",
                "signal_phsp": r"$\Lambda_b\to\Lambda\gamma$" "\n(PHSP)",
                "lambda_pi0": r"$\Lambda_b\to\Lambda\pi^0$", "lambda_eta": r"$\Lambda_b\to\Lambda\eta$",
                "zbb": r"$Z\to b\bar b$", "zcc": r"$Z\to c\bar c$", "zss": r"$Z\to s\bar s$"}

# Plain-text audit labels -> mathtext for the cutflow bars.
STAGE_TEX = {
    "generated": r"Generated $\Lambda_b\to\Lambda(p\pi)\gamma$",
    "proton_track": r"Proton track",
    "both_tracks": r"Proton and pion tracks",
    "three_objects": r"+ reconstructed photon",
    "selected_photon": r"Photon passes IDEA selection",
    "valid_pv": r"Valid reconstructed PV",
    "nonprimary_tracks": r"Both tracks not used in PV",
    "daughter_d0": r"Both daughters $|d_0|/\sigma\geq3$",
    "vertex_fit_valid": r"Valid $\Lambda$ vertex fit",
    "vertex_chi2": r"$\Lambda$ vertex $\chi^2\leq9$",
    "flight_distance": r"PV$\to\Lambda$ $L_{xyz}\geq0.3$ mm",
    "flight_significance": r"$L_{xyz}/\sigma\geq2$",
    "lambda_mass_window": r"$0.7\leq m(p\pi)\leq1.3$ GeV",
    "closest_mass_hypothesis": r"Closest mass hypothesis",
    "candidate_lambda_window": r"$|m(p\pi)-m_\Lambda|\leq12.5$ MeV",
    "lb_mass_window": r"$4.5\leq m(p\pi\gamma)\leq6.5$ GeV",
    "same_hemisphere": r"$\gamma$ in $\Lambda$ thrust hemisphere",
    "lb_energy": r"$E(\Lambda_b)\geq10.5$ GeV",
}
GROUP = {  # colour by what the stage tests
    "generated": "aux", "proton_track": "zbb", "both_tracks": "zbb", "three_objects": "zss",
    "selected_photon": "zss", "valid_pv": "zcc", "nonprimary_tracks": "zcc", "daughter_d0": "zcc",
    "vertex_fit_valid": "lambda_pi0", "vertex_chi2": "lambda_pi0", "flight_distance": "lambda_pi0",
    "flight_significance": "lambda_pi0", "lambda_mass_window": "signal", "closest_mass_hypothesis": "signal",
    "candidate_lambda_window": "signal", "lb_mass_window": "signal", "same_hemisphere": "signal",
    "lb_energy": "signal"}
GROUP_LABEL = {"zbb": "tracking", "zss": "photon", "zcc": "primary vertex / impact parameter",
               "lambda_pi0": r"$\Lambda$ vertex", "signal": "candidate kinematics"}


def load(p):
    return json.loads(Path(p).read_text())


def binom_err(k, n):
    k, n = np.asarray(k, float), np.asarray(n, float)
    e = k / n
    return np.sqrt(e * (1 - e) / n)


# --------------------------------------------------------------------------------------------
def signal_loss_audit(out):
    d = load(AUDIT)
    st = d["stages"]
    n0 = st[0]["decays"]
    fig, ax = plt.subplots(figsize=(10.5, 7.2))
    y = np.arange(len(st))[::-1]
    for yy, s in zip(y, st):
        c = ts.COLORS[GROUP[s["name"]]]
        ax.barh(yy, 100 * s["cumulative_efficiency"], height=0.72, color=c, alpha=0.85)
        loss = 100 * (1 - s["conditional_efficiency"])
        txt = f"{s['decays']:,}  ({100 * s['cumulative_efficiency']:.1f}%)"
        if s["name"] != "generated" and loss >= 0.05:
            txt += f"   −{loss:.1f}% at this step"
        ax.text(100 * s["cumulative_efficiency"] + 0.8, yy, txt, va="center", fontsize=10,
                fontweight="bold" if loss >= 3 else "normal")
    ax.set_yticks(y, [STAGE_TEX[s["name"]] for s in st], fontsize=11)
    ax.tick_params(axis="y", which="both", length=0)
    ax.set_xlim(0, 135)
    ax.set_xticks(np.arange(0, 101, 20))
    ax.set_xlabel(f"Generated signal decays kept [%]  (denominator {n0:,})", loc="center")
    ax.grid(axis="x", alpha=0.25)
    handles = [plt.Rectangle((0, 0), 1, 1, color=ts.COLORS[g], alpha=0.85) for g in GROUP_LABEL]
    ax.legend(handles, GROUP_LABEL.values(), loc="upper center", bbox_to_anchor=(0.45, -0.11), ncol=5, fontsize=10,
              handlelength=1.2, columnspacing=1.2)
    ax.text(0.0, 1.075, ts.DETECTOR, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=11, fontweight="bold")
    ax.text(0.0, 1.015, r"v5 Stage 1 signal cutflow, HELAMP $\Lambda_b\to\Lambda\gamma$, 10k events (both charges)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=11)
    return ts.save(fig, "v5_signal_loss_audit.png", out)


def losses_vs_distance(out):
    d = load(RADIUS)
    edges = np.array(d["bins_mm"]) / 1000.0  # m
    c = np.sqrt(edges[1:] * edges[:-1])
    st = d["stages"]
    style = {"generated": ("aux", "Generated"),
             "both_tracks": ("zbb", "Both tracks + reconstructed photon"),
             "vertex_fit_valid": ("zcc", r"+ valid $\Lambda$ vertex fit"),
             "vertex_chi2": ("zss", r"+ $\Lambda$ vertex $\chi^2\leq9$"),
             "lb_energy": ("signal", r"Full v5 Stage 1 + $E(\Lambda_b)\geq10.5$ GeV")}
    gen = np.array(st["generated"]["per_bin"], float)
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(8.6, 7.4), sharex=True, gridspec_kw={"height_ratios": [3, 2], "hspace": 0.05})
    for k, (col, lab) in style.items():
        h = np.array(st[k]["per_bin"], float)
        kw = dict(fill=True, alpha=0.25) if k == "generated" else {}
        ax.stairs(h, edges, color=ts.COLORS[col], lw=1.8, label=f"{lab}  ({st[k]['decays']:,})", **kw)
        if k != "generated":
            ok = gen > 0
            eff = h[ok] / gen[ok]
            ax2.errorbar(c[ok], eff, yerr=binom_err(h[ok], gen[ok]), fmt="o-", ms=3.5, lw=1.2, color=ts.COLORS[col])
    for a in (ax, ax2):
        for x in (2.02,):
            a.axvline(x, color="0.4", ls=":", lw=1.2)
    ax2.text(1.9, 0.12, "drift chamber\n$R_{\\rm out}=2.02$ m", fontsize=9.5, color="0.3", ha="right")
    ax.set(xscale="log", ylabel="Generated decays / bin")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.95)
    ts.label(ax, sub=r"HELAMP $\Lambda_b\to\Lambda\gamma$, 10k events")
    ax.legend(loc="upper left", fontsize=9.5, bbox_to_anchor=(0.0, 0.8))
    ax2.set(xscale="log", xlabel=r"Generated PV$\to\Lambda$ decay distance $|\vec r\,|$ [m]",
            ylabel="Fraction of generated", ylim=(0, 1.08), xlim=(edges[0], edges[-1]))
    ax2.grid(alpha=0.25)
    fig.align_ylabels([ax, ax2])
    return ts.save(fig, "v5_signal_losses_vs_lambda_decay_distance.png", out)


def _bars(ax, names, s1, s2, cond, log=False, fmt="{:.1f}%"):
    x = np.arange(len(names))
    w = 0.38
    for i, n in enumerate(names):
        col = ts.COLORS[SAMPLE_KEY[n]]
        ax.bar(x[i] - w / 2, s1[i], w, color=col, alpha=0.4, edgecolor=col, lw=1.2)
        ax.bar(x[i] + w / 2, s2[i], w, color=col, alpha=0.95, edgecolor=col, lw=1.2)
        top = max(s1[i], s2[i])
        ax.text(x[i], top * (1.6 if log else 1.0) + (0 if log else 1.5), r"$\varepsilon_2=$" + fmt.format(100 * cond[i]),
                ha="center", va="bottom", fontsize=10)
    ax.set_xticks(x, [SAMPLE_LABEL[n] for n in names], fontsize=12)
    ax.tick_params(axis="x", which="both", length=0)
    ax.grid(axis="y", alpha=0.25)


def _bar_legend(ax, loc="upper right"):
    h = [plt.Rectangle((0, 0), 1, 1, color="0.35", alpha=0.4), plt.Rectangle((0, 0), 1, 1, color="0.35", alpha=0.95)]
    ax.legend(h, ["Stage 1 / generated events", "Stage 1 + BDT$>$0.4 (Stage 2) / generated events"], loc=loc, fontsize=10,
              title=r"$\varepsilon_2$ = Stage 2 / Stage 1 events", title_fontsize=10)


def event_efficiency(out):
    d = load(EFF)["samples"]
    forced = ["signal_physics", "signal_phsp", "lambda_pi0", "lambda_eta"]
    incl = ["zbb", "zcc", "zss"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 5.4), gridspec_kw={"width_ratios": [4, 3], "wspace": 0.25})
    g = lambda names, k: [100 * d[n][k] for n in names]  # noqa: E731
    _bars(a1, forced, g(forced, "stage1_event_efficiency"), g(forced, "cumulative_event_efficiency"),
          [d[n]["stage2_event_retention"] for n in forced])
    a1.set_ylim(0, 112)
    a1.set_yticks(np.arange(0, 101, 20))
    a1.set_ylabel("Selected events / generated events [%]")
    ts.label(a1, sub=r"forced-decay samples, $10^6$ events each")
    _bar_legend(a1, loc="upper right")
    a1.get_legend().set_bbox_to_anchor((1.0, 0.83))
    _bars(a2, incl, g(incl, "stage1_event_efficiency"), g(incl, "cumulative_event_efficiency"),
          [d[n]["stage2_event_retention"] for n in incl], log=True, fmt="{:.2f}%")
    a2.set_yscale("log")
    a2.set_ylim(1e-4, 300)
    a2.set_ylabel("Selected events / generated events [%]")
    ts.label(a2, sub="inclusive Z samples")
    n_txt = "  ".join(f"{SAMPLE_LABEL[n]}: {d[n]['counts']['eventsProcessed'] / 1e6:.0f}M" for n in incl)
    a2.text(0.03, 0.83, "generated: " + n_txt, transform=a2.transAxes, fontsize=9, color="0.25", va="top")
    return ts.save(fig, "stage1_stage2_event_efficiency.png", out)


def gamma_efficiency(out):
    d = load(GAMMA_EFF)["samples"]
    names = ["signal_physics", "signal_phsp", "lambda_pi0", "lambda_eta"]
    fig, ax = plt.subplots(figsize=(8.4, 5.6))
    _bars(ax, names, [100 * d[n]["stage1_event_efficiency"] for n in names],
          [100 * d[n]["stage2_cumulative_event_efficiency"] for n in names],
          [d[n]["stage2_conditional_event_efficiency"] for n in names])
    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.set_ylabel("Selected events / generated events [%]")
    ts.label(ax, sub=r"$10^6$ generated events per sample")
    _bar_legend(ax, loc="upper right")
    return ts.save(fig, "signal_gamma_efficiency_stage1_stage2.png", out)


def phsp_acceptance(out):
    d = load(PHSP_ACC)
    b = d["bins"]
    lo = np.array([x["cos_theta_p_low"] for x in b]); hi = np.array([x["cos_theta_p_high"] for x in b])
    c, w = 0.5 * (lo + hi), 0.5 * (hi - lo)
    gen = np.array([x["generated_decays"] for x in b]); s1 = np.array([x["stage1_unique_decays"] for x in b])
    s2 = np.array([x["stage2_unique_decays"] for x in b])
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(8.2, 6.6), sharex=True, gridspec_kw={"height_ratios": [3, 1.3], "hspace": 0.05})
    ax.errorbar(c - 0.012, s1 / gen, yerr=binom_err(s1, gen), xerr=w, fmt="o", ms=5, color=ts.COLORS["zbb"],
                label=f"truth-matched Stage 1 / generated  ({100 * d['overall_stage1_efficiency']:.1f}%)")
    ax.errorbar(c + 0.012, s2 / gen, yerr=binom_err(s2, gen), xerr=w, fmt="s", ms=5, color=ts.COLORS["signal"],
                label=f"Stage 1 + BDT$>$0.4 / generated  ({100 * d['overall_stage2_cumulative_efficiency']:.1f}%)")
    ax.set_ylim(0.40, 0.72)
    ax.set_ylabel("Acceptance")
    ts.label(ax, sub=f"PHSP $\\Lambda_b\\to\\Lambda\\gamma$, {d['generated_direct_decays']:,} generated decays")
    ax.legend(loc="lower center", fontsize=10.5)
    ax.grid(alpha=0.25)
    ax2.errorbar(c, s2 / s1, yerr=binom_err(s2, s1), xerr=w, fmt="s", ms=4, color=ts.COLORS["signal"])
    ax2.axhline(1, color="0.4", lw=1, ls=":")
    ax2.set(xlabel=r"Generated $\cos\theta_p$", ylabel="Stage 2 / Stage 1", xlim=(-1, 1), ylim=(0.99, 1.003))
    ax2.grid(alpha=0.25)
    fig.align_ylabels([ax, ax2])
    return ts.save(fig, "phsp_costhetap_stage1_stage2_acceptance.png", out)


# --------------------------------------------------------------------------------------------
def _photon_arrays(score_cut, max_files):
    CACHE.mkdir(parents=True, exist_ok=True)
    cache = CACHE / f"signal_photon_energy_score{score_cut}_files{max_files}.npz"
    if cache.exists():
        z = np.load(cache)
        return z["er"], z["et"], int(z["files"])
    sys.path.insert(0, str(ts.REPO / "studies/reconstruction"))
    import plot_v5_signal_photon_response as pr
    files = sorted(glob.glob(pr.D))[:max_files]
    with ProcessPoolExecutor(min(32, len(files))) as ex:
        parts = list(ex.map(pr.read, files, [score_cut] * len(files)))
    er = np.concatenate([p[0] for p in parts]); et = np.concatenate([p[1] for p in parts])
    ok = (et > 0) & (er > 0)
    np.savez(cache, er=er[ok], et=et[ok], files=len(files))
    return er[ok], et[ok], len(files)


def card_resolution(e):
    """cards/card_IDEA.tcl ECalResolutionFormula (same for |eta| <= 0.88 and 0.88 < |eta| <= 3)."""
    return np.sqrt((0.005 * e) ** 2 + e * 0.03 ** 2 + 0.002 ** 2) / e


def photon_response(out):
    ref = load(PHOTON_JSON)
    er, et, nfiles = _photon_arrays(ref["score_cut"], ref["files"])
    if len(et) != ref["candidates"]:
        raise SystemExit(f"photon candidates {len(et)} != frozen JSON {ref['candidates']}")
    rows = ref["bins"]  # Gaussian-core results from the frozen JSON (same function, same input)
    fig = plt.figure(figsize=(13.5, 5.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1], height_ratios=[3, 1.3], hspace=0.06, wspace=0.24)
    a1 = fig.add_subplot(gs[:, 0]); a2 = fig.add_subplot(gs[0, 1]); a3 = fig.add_subplot(gs[1, 1], sharex=a2)
    b = np.linspace(0, 45, 46)
    a1.hist(et, b, histtype="stepfilled", color=ts.COLORS["signal"], alpha=0.25, label=r"true $E_\gamma$")
    a1.hist(et, b, histtype="step", color=ts.COLORS["signal"], lw=1.6)
    h, _ = np.histogram(er, b)
    ts.points(a1, b, h.astype(float), label=r"reconstructed $E_\gamma$", color="black")
    a1.axvline(2, ymax=0.62, color="0.4", ls=":", lw=1.2)
    a1.text(2.6, 0.62, "photon threshold\n$E\\geq2$ GeV", transform=a1.get_xaxis_transform(), fontsize=9, color="0.3")
    a1.set(xlabel=r"$E_\gamma$ [GeV]", ylabel="Signal candidates / GeV", xlim=(0, 45))
    ts.headroom(a1, 1.45)
    ts.label(a1, sub=f"HELAMP $\\Lambda_b\\to\\Lambda\\gamma$, baseline selection, {len(et):,} candidates")
    a1.legend(loc="upper right", bbox_to_anchor=(1.0, 0.84))
    c = np.array([0.5 * (r["e_lo"] + r["e_hi"]) for r in rows]); w = np.array([0.5 * (r["e_hi"] - r["e_lo"]) for r in rows])
    x = np.linspace(1.5, 41, 300)
    a2.plot(x, 100 * card_resolution(x), color=ts.COLORS["zbb"], lw=2,
            label="IDEA Delphes card:\n" r"$\sigma_E/E=\sqrt{0.005^2+0.03^2/E+(0.002/E)^2}$")
    a2.errorbar(c, [r["sigma_pct"] for r in rows], xerr=w, yerr=[r["sigma_err"] for r in rows], fmt="o", ms=4.5,
                color="black", label=r"Gaussian core of $(E_{\rm reco}-E_{\rm true})/E_{\rm true}$")
    a2.set(ylabel=r"$\sigma(E)/E$ [%]", ylim=(0, 2.6))
    a2.tick_params(labelbottom=False)
    a2.legend(loc="upper right", fontsize=10)
    a2.grid(alpha=0.25)
    a3.errorbar(c, [r["bias_pct"] for r in rows], xerr=w, fmt="o", ms=4, color="black")
    a3.axhline(0, color="0.4", lw=1, ls=":")
    a3.set(xlabel=r"True $E_\gamma$ [GeV]", ylabel="bias [%]", ylim=(-0.5, 0.5), xlim=(0, 42))
    a3.grid(alpha=0.25)
    fig.align_ylabels([a2, a3])
    return ts.save(fig, "signal_photon_energy_resolution.png", out)


FIGS = {
    "v5_signal_loss_audit": signal_loss_audit,
    "v5_signal_losses_vs_lambda_decay_distance": losses_vs_distance,
    "stage1_stage2_event_efficiency": event_efficiency,
    "signal_gamma_efficiency_stage1_stage2": gamma_efficiency,
    "phsp_costhetap_stage1_stage2_acceptance": phsp_acceptance,
    "signal_photon_energy_resolution": photon_response,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="*", choices=list(FIGS), help="figure names (default: all)")
    ap.add_argument("--output-dir", type=Path, default=ts.FIGDIR)
    args = ap.parse_args()
    for name in args.only or FIGS:
        t = time.time()
        p = FIGS[name](args.output_dir)
        print(f"{name}: {p}  ({time.time() - t:.1f} s)", flush=True)


if __name__ == "__main__":
    main()
