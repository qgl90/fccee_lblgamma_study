#!/usr/bin/env python3
"""Presentation figures for B0/Bs -> gamma gamma feasibility (frozen inputs only).

This is deliberately separate from studies/calo_designs/gg_sm_reach.py: it does
not read candidate tuples, refit a shape, optimise a cut, or change the frozen
reach.  It reads the frozen reach, v3 signal summary and veto JSON files and
renders the accessibility plots used by the 2026-12-11 review deck and website.

Usage (from the repository root):
  myenv/bin/python studies/calo_designs/gg_b0_feasibility.py
  myenv/bin/python studies/calo_designs/gg_b0_feasibility.py \
      --out presentations/b0_gammagamma_feasibility_20261211/figures \
      --web-out studies/calo_designs/figures
"""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
DESIGNS = ["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
LABELS = {
    "nominal": "Delphes IDEA\n(nominal)",
    "idea_delphes": "IDEA towers\n(emulated)",
    "idea_crystal": "IDEA crystal\n10 mm",
    "cld": "CLD Si-W\n5 mm",
    "allegro": "ALLEGRO LAr\n5 mm",
    "grainita": "GRAiNITA\n10 mm",
    "best": "best case\n5 mm",
}
SHORT = {
    "nominal": "Delphes IDEA", "idea_delphes": "IDEA towers",
    "idea_crystal": "IDEA crystal", "cld": "CLD", "allegro": "ALLEGRO",
    "grainita": "GRAiNITA", "best": "best",
}
COLORS = {
    "nominal": "#4c4c4c", "idea_delphes": "#8c8c8c", "idea_crystal": "#0072B2",
    "cld": "#D55E00", "allegro": "#CC79A7", "grainita": "#009E73", "best": "#E69F00",
}
VETO_KEYS = {
    "nominal": "idea_delphes|tower (closure)",
    "idea_delphes": "idea_delphes|tower (closure)",
    "idea_crystal": "idea_crystal|upstream IDEA card",
    "cld": "cld|a2", "allegro": "allegro|a2",
    "grainita": "grainita|ALFA card", "best": "best|a0.8",
}
SCENARIO = "pi0_0p2_eta_1p0"


def load(path):
    return json.loads(Path(path).read_text())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def selected(reach, design):
    row = reach["designs"][design]
    cut = row["best_cut_B0"]
    return cut, row["cuts"][str(cut)]


def veto_entry(veto, design):
    cfg = veto["configs"][VETO_KEYS[design]]
    matches = [x for x in cfg["combined"] if x["pi0_t"] == 0.2 and x["eta_t"] == 1.0]
    if len(matches) != 1:
        raise ValueError(f"veto scenario not unique for {design}")
    return matches[0]


def finish(fig, out, name, sources):
    fig.savefig(out / name, dpi=190, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(name)


def significance_scan(reach, out, sources):
    cuts = [float(c) for c in reach["designs"]["best"]["cuts"]]
    x = np.arange(len(cuts))
    fig, axes = plt.subplots(2, 4, figsize=(15.2, 7.5), sharex=True, sharey=True)
    for ax, design in zip(axes.flat, DESIGNS):
        row = reach["designs"][design]
        none = [row["cuts"][str(c)]["none"]["Z_B0"] for c in cuts]
        veto = [row["cuts"][str(c)][SCENARIO]["Z_B0"] for c in cuts]
        ax.plot(x, none, "--o", ms=3, lw=1.2, color=COLORS[design], label="no veto")
        ax.plot(x, veto, "-o", ms=3.5, lw=1.8, color=COLORS[design], label="with veto")
        best = row["best_cut_B0"]
        ib = cuts.index(float(best))
        z = row["cuts"][str(best)][SCENARIO]["Z_B0"]
        ax.plot(ib, z, marker="*", ms=14, color="black", zorder=5)
        ax.annotate(f"{z:.2f} at {best:g}", (ib, z), xytext=(-5, 10),
                    textcoords="offset points", ha="right", fontsize=9, fontweight="bold")
        ax.axhline(3, color="#777777", lw=0.8, ls=":")
        ax.axhline(5, color="#b22222", lw=1.0, ls="-.")
        ax.set_title(SHORT[design], fontsize=11, fontweight="bold")
        ax.set_ylim(0, 6.6)
        ax.grid(axis="y", alpha=0.2)
        ax.tick_params(labelsize=8)
    ax = axes.flat[-1]
    vals = [selected(reach, d)[1][SCENARIO]["Z_B0"] for d in DESIGNS]
    ax.bar(np.arange(len(DESIGNS)), vals, color=[COLORS[d] for d in DESIGNS])
    ax.axhline(5, color="#b22222", lw=1.0, ls="-.")
    ax.set_xticks(np.arange(len(DESIGNS)), [SHORT[d].replace(" ", "\n") for d in DESIGNS], fontsize=7)
    ax.set_title("selected working points", fontsize=11, fontweight="bold")
    ax.grid(axis="y", alpha=0.2)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.12, f"{v:.2f}", ha="center", fontsize=8)
    for ax in axes[-1, :]:
        ax.set_xticks(x[::2], [f"{cuts[i]:g}" for i in range(0, len(cuts), 2)], rotation=40, ha="right", fontsize=8)
        ax.set_xlabel("BDT score threshold (scan points equally spaced)", fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"expected Asimov $Z(B^0\to\gamma\gamma)$", fontsize=9)
    axes[0, 0].legend(loc="upper left", fontsize=8, frameon=False)
    fig.suptitle("B$^0$ expected discovery significance: full measured Z$\\to q\\bar q$ background", fontsize=14, fontweight="bold")
    fig.text(0.5, 0.005, "Dashed: no veto. Solid: named pi0_0p2_eta_1p0 scenario (light-flavour efficiency = Zbb by factorisation). Stars: per-design selected cuts. 0.99998 is MC-limited.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.035, 1, 0.96))
    finish(fig, out, "gg_feas_significance_scan.png", sources)


def component_yields(reach, out, sources):
    comps = [("B0", r"$B^0\to\gamma\gamma$"), ("Bs", r"$B_s\to\gamma\gamma$"),
             ("pi0pi0", r"$B^0\to\pi^0\pi^0$ (fixed)"), ("zbb", r"Z$\to q\bar q$")]
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.3), gridspec_kw={"width_ratios": [2.1, 1]})
    ax = axes[0]
    width = 0.09
    x = np.arange(len(DESIGNS))
    for j, (key, label) in enumerate(comps):
        for k, scenario in enumerate(("none", SCENARIO)):
            vals = [selected(reach, d)[1][scenario]["yields"][key] for d in DESIGNS]
            pos = x + (j - 1.5) * 2 * width + k * width
            ax.bar(pos, vals, width=width, color=plt.cm.viridis(j / 4),
                   alpha=0.45 if k == 0 else 0.95,
                   edgecolor="black" if k == 0 else "none", linewidth=0.4,
                   label=label + (" (no veto / veto)" if k == 0 else ""))
    ax.set_yscale("log")
    ax.set_ylim(1e3, 1e8)
    ax.set_xticks(x, [SHORT[d] for d in DESIGNS], rotation=25, ha="right", fontsize=9)
    ax.set_ylabel("expected candidates in 4.6–6.0 GeV (log scale)", fontsize=10)
    ax.set_title("At each design's selected BDT working point", fontsize=11, fontweight="bold")
    ax.grid(axis="y", which="both", alpha=0.2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=plt.cm.viridis(j / 4)) for j in range(4)]
    handles += [plt.Rectangle((0, 0), 1, 1, color="gray", alpha=a) for a in (0.45, 0.95)]
    ax.legend(handles, [x[1] for x in comps] + ["no veto", "with veto"], fontsize=8, ncol=2, frameon=False)
    ax = axes[1]
    b0 = [selected(reach, d)[1]["none"]["Z_B0"] for d in DESIGNS]
    bv = [selected(reach, d)[1][SCENARIO]["Z_B0"] for d in DESIGNS]
    xx = np.arange(len(DESIGNS))
    ax.bar(xx - 0.19, b0, 0.38, color="#999999", label="no veto")
    ax.bar(xx + 0.19, bv, 0.38, color="#0072B2", label="with veto")
    ax.axhline(5, color="#b22222", ls="-.", lw=1)
    ax.set_xticks(xx, [SHORT[d].replace(" ", "\n") for d in DESIGNS], fontsize=7)
    ax.set_ylabel(r"$Z(B^0)$", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    for i, v in enumerate(bv):
        ax.text(i + 0.19, v + 0.12, f"{v:.2f}", ha="center", fontsize=7)
    fig.suptitle("Expected physical yields, not raw MC counts: the veto scales B$^0$, B$_s$ and Z$\\to q\\bar q$, but not the fixed $\\pi^0\\pi^0$ term",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    finish(fig, out, "gg_feas_component_yields.png", sources)


def zflavour(reach, out, sources):
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))
    flavours = ["zbb", "zcc", "zss", "zud"]
    labels = [r"Z$\to b\bar b$", r"Z$\to c\bar c$", r"Z$\to s\bar s$", r"Z$\to u\bar u+d\bar d$"]
    cols = ["#4c4c4c", "#0072B2", "#009E73", "#D55E00"]
    for ax, cut in zip(axes, (0.9999, 0.99995)):
        info = reach["designs"]["best"]["cuts"][str(cut)]["info"]["zbb"]
        raw = [info["raw_by_flavour"][f] for f in flavours]
        exp = [info["expected_by_flavour"][f] / 1e6 for f in flavours]
        bars = ax.bar(np.arange(4), exp, color=cols, width=0.62)
        ax.set_xticks(np.arange(4), labels, fontsize=9)
        ax.set_ylabel("expected Z background [millions]", fontsize=10)
        ax.set_title(f"BDT > {cut:g}: raw = {info['raw']:,}, expected = {info['expected']/1e6:.3f}M", fontsize=11, fontweight="bold")
        ax.grid(axis="y", alpha=0.2)
        ax.set_ylim(0, max(exp) * 1.28)
        for b, n, e in zip(bars, raw, exp):
            ax.text(b.get_x() + b.get_width()/2, e + max(exp)*0.035, f"{e:.3f}M\nraw {n}", ha="center", fontsize=9)
    fig.suptitle("Z$\\to q\\bar q$ composition after the tight BDT cut: the light flavours dominate", fontsize=13, fontweight="bold")
    fig.text(0.5, 0.01, "Expected = per-candidate MC weight × raw surviving rows in the fit range. Same nominal fake mass shape for every design. Raw counts show the MC-statistics limitation.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.06, 1, 0.91))
    finish(fig, out, "gg_feas_zflavour.png", sources)


def mass_and_fakes(signals, out, sources):
    sep = signals["separation_gammagamma"]
    fake = signals["bd2pi0pi0_fake_rate_per_generated"]
    if fake["generated"] != 100000:
        raise ValueError("this plot requires the v3 100k fake-rate summary")
    width = [1000 * signals["modes"]["bd2gammagamma"]["designs"][d]["width_gev"] for d in DESIGNS]
    nsig = [sep[d]["nsigma"] for d in DESIGNS]
    fbs = [100 * fake["designs"][d]["bs_window"] for d in DESIGNS]
    fb0 = [100 * fake["designs"][d]["b0_window"] for d in DESIGNS]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    y = np.arange(len(DESIGNS))[::-1]
    axes[0].barh(y, width, color=[COLORS[d] for d in DESIGNS])
    axes[0].set_yticks(y, [SHORT[d] for d in DESIGNS], fontsize=9)
    axes[0].set_xlabel(r"$B^0\to\gamma\gamma$ width, IQR/1.35 [MeV]", fontsize=9)
    for yy, v in zip(y, width):
        axes[0].text(v + 2, yy, f"{v:.1f}", va="center", fontsize=8)
    axes[1].barh(y, nsig, color=[COLORS[d] for d in DESIGNS])
    axes[1].set_yticks(y, [], fontsize=9)
    axes[1].set_xlabel(r"$B_s/B^0$ separation $\Delta\mu/\bar\sigma$", fontsize=9)
    for yy, v in zip(y, nsig):
        axes[1].text(v + 0.05, yy, f"{v:.2f}", va="center", fontsize=8)
    w = 0.35
    axes[2].barh(y + w/2, fbs, height=w, color="#0072B2", label=r"in $B_s$ window")
    axes[2].barh(y - w/2, fb0, height=w, color="#D55E00", label=r"in $B^0$ window")
    axes[2].set_yticks(y, [], fontsize=9)
    axes[2].set_xlabel(r"$B^0\to\pi^0\pi^0$: events with a candidate [% of 100k generated]", fontsize=9)
    axes[2].legend(fontsize=8, frameon=False, loc="lower right")
    for yy, a, b in zip(y, fbs, fb0):
        axes[2].text(a + 0.03, yy + w/2, f"{a:.3f}", va="center", fontsize=7)
        axes[2].text(b + 0.03, yy - w/2, f"{b:.3f}", va="center", fontsize=7)
    for ax in axes:
        ax.grid(axis="x", alpha=0.2)
        ax.set_xlim(0, max(ax.get_xlim()[1], ax.get_xlim()[1] * 1.18))
    axes[0].set_title("mass resolution", fontsize=11, fontweight="bold")
    axes[1].set_title("twin-peak separation", fontsize=11, fontweight="bold")
    axes[2].set_title(r"merged $\pi^0\pi^0$ fake diagnostic (no BDT)", fontsize=11, fontweight="bold")
    fig.suptitle("Why the calorimeter matters: v3 100k signal and feed-down samples", fontsize=13, fontweight="bold")
    fig.text(0.5, 0.01, "Fake percentages: at least one candidate in the stated ±100 MeV window per generated B$^0\\to\\pi^0\\pi^0$ decay. They are not the fit-yield denominator.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.06, 1, 0.91))
    finish(fig, out, "gg_feas_mass_and_fakes.png", sources)


def veto_plot(reach, veto, out, sources):
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.9))
    x = np.arange(len(DESIGNS))
    w = 0.25
    for j, (key, label) in enumerate((("bd2gammagamma", r"$B^0$ kept"),
                                      ("bs2gammagamma", r"$B_s$ kept"),
                                      ("zbb", "Zbb kept = assumed Zcc/ss/ud"))):
        vals = []
        for d in DESIGNS:
            v = veto_entry(veto, d)
            vals.append(v["signal_kept"][key] if key != "zbb" else v["zbb_kept"])
        axes[0].bar(x + (j - 1) * w, vals, w, label=label,
                    color=["#0072B2", "#009E73", "#D55E00"][j])
        for xx, val in zip(x + (j - 1) * w, vals):
            axes[0].text(xx, val + 0.018, f"{val:.2f}", ha="center", fontsize=7, rotation=90)
    axes[0].set_xticks(x, [SHORT[d].replace(" ", "\n") for d in DESIGNS], fontsize=8)
    axes[0].set_ylim(0, 1.25)
    axes[0].set_ylabel("fraction kept after pi0_0p2_eta_1p0", fontsize=10)
    axes[0].set_title("Measured signal and Zbb factors", fontsize=11, fontweight="bold")
    axes[0].grid(axis="y", alpha=0.2)
    axes[0].legend(fontsize=8, frameon=False, loc="upper left")
    ratio = []
    for d in DESIGNS:
        cut, b = selected(reach, d)
        ratio.append(b[SCENARIO]["Z_B0"] / b["none"]["Z_B0"])
    axes[1].bar(x, ratio, color=[COLORS[d] for d in DESIGNS], width=0.62)
    axes[1].axhline(1, color="black", lw=0.8)
    axes[1].set_xticks(x, [SHORT[d].replace(" ", "\n") for d in DESIGNS], fontsize=8)
    axes[1].set_ylabel(r"$Z(B^0)$ with veto / without veto", fontsize=10)
    axes[1].set_title("Net gain at the selected BDT cut", fontsize=11, fontweight="bold")
    axes[1].grid(axis="y", alpha=0.2)
    for xx, val in zip(x, ratio):
        axes[1].text(xx, val + 0.035, f"{val:.2f}×", ha="center", fontsize=9, fontweight="bold")
    fig.suptitle("Named veto scenario: fake-photon rejection outweighs the signal loss; B$^0\\to\\pi^0\\pi^0$ yield is unchanged",
                 fontsize=13, fontweight="bold")
    fig.text(0.5, 0.01, "Factors measured at BDT > 0.4 and factorised to the selected tighter cut. This is a scenario, not a PI-endorsed reference selection.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.06, 1, 0.91))
    finish(fig, out, "gg_feas_veto_factors.png", sources)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reach", type=Path, default=REPO / "docs/data/gg_sm_reach_20261210.json")
    ap.add_argument("--signals", type=Path, default=REPO / "presentations/calo_designs_v3_20261206/signal_designs_summary.json")
    ap.add_argument("--veto", type=Path, default=REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json")
    ap.add_argument("--out", type=Path, default=REPO / "presentations/b0_gammagamma_feasibility_20261211/figures")
    ap.add_argument("--web-out", type=Path, default=REPO / "studies/calo_designs/figures")
    args = ap.parse_args()
    reach, signals, veto = load(args.reach), load(args.signals), load(args.veto)
    sources = {str(p.relative_to(REPO)): sha(p) for p in (args.reach, args.signals, args.veto)}
    # Cross-file consistency checks before drawing any conclusion.
    for d in DESIGNS:
        cut, b = selected(reach, d)
        if b[SCENARIO]["yields"]["pi0pi0"] != b["none"]["yields"]["pi0pi0"]:
            raise ValueError(f"pi0pi0 must be fixed in the fit: {d}")
        if not b["none"]["profile_converged"]["B0"] or not b[SCENARIO]["profile_converged"]["B0"]:
            raise ValueError(f"unconverged selected fit: {d}")
    args.out.mkdir(parents=True, exist_ok=True)
    significance_scan(reach, args.out, sources)
    component_yields(reach, args.out, sources)
    zflavour(reach, args.out, sources)
    mass_and_fakes(signals, args.out, sources)
    veto_plot(reach, veto, args.out, sources)
    derived = {
        "description": "Presentation-only rendering of frozen B -> gamma gamma reach; no refit or cut optimisation.",
        "sources": sources,
        "veto_scenario": SCENARIO,
        "selected": {
            d: {
                "bdt_cut": selected(reach, d)[0],
                "Z_B0_no_veto": selected(reach, d)[1]["none"]["Z_B0"],
                "Z_B0_veto": selected(reach, d)[1][SCENARIO]["Z_B0"],
                "ul_bf_B0_veto": selected(reach, d)[1][SCENARIO]["ul_bf_B0"],
                "yields_no_veto": selected(reach, d)[1]["none"]["yields"],
                "yields_veto": selected(reach, d)[1][SCENARIO]["yields"],
                "signal_efficiency": selected(reach, d)[1]["info"]["bd2gammagamma"]["eff"],
                "signal_dscb_sigma_mev": selected(reach, d)[1]["info"]["bd2gammagamma"]["sigma_mev"],
                "raw_z_by_flavour": selected(reach, d)[1]["info"]["zbb"]["raw_by_flavour"],
                "expected_z_by_flavour": selected(reach, d)[1]["info"]["zbb"]["expected_by_flavour"],
            } for d in DESIGNS
        },
        "veto_kept": {
            d: {"B0": veto_entry(veto, d)["signal_kept"]["bd2gammagamma"],
                "Bs": veto_entry(veto, d)["signal_kept"]["bs2gammagamma"],
                "Zbb": veto_entry(veto, d)["zbb_kept"]} for d in DESIGNS
        },
    }
    text = json.dumps(derived, indent=1) + "\n"
    (args.out / "gg_b0_feasibility_summary.json").write_text(text)
    (args.out / "figure_sources.json").write_text(json.dumps(sources, indent=1) + "\n")
    if args.web_out:
        args.web_out.mkdir(parents=True, exist_ok=True)
        for name in ("gg_feas_significance_scan.png", "gg_feas_component_yields.png",
                     "gg_feas_zflavour.png", "gg_feas_mass_and_fakes.png", "gg_feas_veto_factors.png"):
            (args.web_out / name).write_bytes((args.out / name).read_bytes())
    print(f"wrote 5 figures and derived summary to {args.out}")
    for path, digest in sources.items():
        print(f"{digest}  {path}")


if __name__ == "__main__":
    main()