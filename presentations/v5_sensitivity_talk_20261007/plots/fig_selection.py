#!/usr/bin/env python3
"""Selection and working-point figures of the v5 sensitivity talk, in the talk style.

Redraws, from the cached v5 Stage-2 tables (studies/reconstruction/v5_stage2_tables.py)
and with the selection, weights and yields of studies/reconstruction/scan_v5_stage2_fom.py
and plot_v5_veto_diagnostics.py (imported, not reimplemented):

  fom_<scenario>_scan.png                    FoM and expected yields vs BDT score cut
  fom_<scenario>_mass_zqq_only.png           m(p pi gamma) stack at the working point
  fom_lambda3_arm_narrow_mass_with_feeddown  same, with Lambda eta / Lambda pi0
  fom_lambda3_arm_narrow_costhetap_with_feeddown
  arm_plane.png                              Armenteros plane, signal vs background
  veto_variables.png                         pi0 / eta photon-pair veto variables

The yields at the working point are checked against
outputs/plots/stage2_v5_fom_scan_20261007/fom_scan.json before any figure is written.

  myenv/run python presentations/v5_sensitivity_talk_20261007/plots/fig_selection.py [--only NAME]
"""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import talk_style as ts  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

# LHCb2 draws 20-pt major / 10-pt minor ticks, which cross the bars at slide size.
# Local override; proposed for talk_style.setup() so all figure groups share it.
plt.rcParams.update({f"{a}tick.{w}.size": v for a in "xy" for w, v in (("major", 7), ("minor", 3.5))})
plt.rcParams.update({f"{a}tick.{w}.width": v for a in "xy" for w, v in (("major", 1.1), ("minor", 0.8))})
plt.rcParams["axes.formatter.use_mathtext"] = True

sys.path.insert(0, str(ts.REPO / "studies/reconstruction"))
import scan_v5_stage2_fom as scan  # noqa: E402
import plot_v5_veto_diagnostics as vdiag  # noqa: E402
import v5_stage2_tables as tables  # noqa: E402

CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/stage2_v5_bdt0p4_tables")
FOM_JSON = ts.REPO / "outputs/plots/stage2_v5_fom_scan_20261007/fom_scan.json"
SAMPLES = ("signal",) + scan.BG + scan.FEED
SCEN_TEXT = {
    "baseline": r"BDT, $|\Delta m(p\pi)|\leq12.5$ MeV",
    "lambda3": r"BDT, $|\Delta m(p\pi)|\leq3$ MeV",
    "lambda3_arm_narrow": r"BDT, $|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$ veto",
    "lambda3_arm_broad": r"BDT, $|\Delta m(p\pi)|\leq3$ MeV, broad $K^0_S$ veto",
    "lambda3_arm_narrow_pi0": r"BDT, $|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$ veto, $\pi^0$ veto",
    "lambda3_arm_narrow_pi0eta": r"BDT, $|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$, $\pi^0$ and $\eta$ vetoes",
}


def load():
    """Cached tables (Parquet + metadata written by v5_stage2_tables.load_sample)."""
    frames, info = {}, {}
    for s in SAMPLES:
        meta = json.loads((CACHE / f"{s}.json").read_text())
        if meta["branches"] != tables.BRANCHES + tables.DERIVED:
            sys.exit(f"{CACHE}/{s}: cache branches differ from v5_stage2_tables; rerun scan_v5_stage2_fom.py")
        frames[s], info[s] = pd.read_parquet(CACHE / f"{s}.parquet"), meta["info"]
    return frames, info


def cross_check(frames, info, ref):
    """Expected yields at the chosen score per scenario must equal fom_scan.json."""
    window = tuple(ref["window_gev"])
    rows = []
    for scen, r in ref["scenarios"].items():
        p = r["chosen_on_validation"]
        thr = np.array([p["score_cut"]])
        test = scan.yields(frames, info, scen, window, thr, 2, ref["floor_events"])
        feed = scan.yields({k: frames[k] for k in scan.FEED}, info, scen, window, thr, None, 0.)
        for k in ("signal",) + scan.BG:
            for key in ("expected", "conservative"):
                a, b = float(test[k][key][0]), p["test"][k][key]
                if not np.isclose(a, b, rtol=1e-9, atol=0):
                    sys.exit(f"cross-check failed: {scen} {k} {key}: {a} vs {b}")
            if int(test[k]["raw"][0]) != p["test"][k]["raw"]:
                sys.exit(f"cross-check failed: {scen} {k} raw")
        for k in scan.FEED:
            if not np.isclose(float(feed[k]["expected"][0]), p["feed_down_all_events"][k]["expected"], rtol=1e-9):
                sys.exit(f"cross-check failed: {scen} {k}")
        rows.append(f"{scen}: S={p['test']['signal']['expected']:.6g} "
                    + " ".join(f"{k}={p['test'][k]['conservative']:.6g}({p['test'][k]['raw']})" for k in scan.BG))
    return rows


def sci(x):
    if x == 0:
        return "0"
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    return f"{m:.2f}" + r"$\times10^{" + str(e) + "}$" if abs(e) >= 3 else f"{x:.0f}"


# ---------------------------------------------------------------- scans
def fig_scan(scen, frames, info, ref, out, name=None):
    r = ref["scenarios"][scen]
    s = r["scan"]
    thr = np.array(s["thresholds"]); x = 1 - thr
    cut = r["chosen_on_validation"]["score_cut"]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.0, 7.4), sharex=True, gridspec_kw={"height_ratios": [1, 1.15], "hspace": 0.06})
    a1.plot(x, s["validation_fom_conservative"], color="black", label="validation (used for the choice)")
    a1.plot(x, s["test_fom_conservative"], color=ts.COLORS["signal"], label="test")
    a1.plot(x, s["test_fom_central"], color=ts.COLORS["signal"], ls="--", lw=1.3, label="test, no 3-event floor on B")
    a1.set_ylabel(r"$S/\sqrt{S+B_{b\bar b}+B_{c\bar c}+B_{s\bar s}}$")
    a1.set_ylim(0, max(s["validation_fom_conservative"]) * 1.75)
    a1.legend(loc="upper right", bbox_to_anchor=(1.0, 0.84), fontsize=10)
    ts.label(a1, sub=SCEN_TEXT[scen] + r";  $5.4<m(p\pi\gamma)<5.9$ GeV")
    for k in ("signal",) + scan.BG:
        a2.plot(x, s["test"][k]["expected"], color=ts.COLORS[k], label=ts.LABELS[k])
    # 3-event floor (95% CL upper limit) used where a background species runs out of MC.
    test = scan.yields(frames, info, scen, tuple(ref["window_gev"]), thr, 2, ref["floor_events"])
    for k in scan.BG:
        a2.plot(x, test[k]["conservative"], color=ts.COLORS[k], ls=":", lw=1.3)
    a2.plot([], [], color="0.4", ls=":", lw=1.3, label="with 3-event floor")
    for ax in (a1, a2):
        ax.axvline(1 - cut, color="0.35", ls="-.", lw=1.1)
    a1.text(1 - cut, a1.get_ylim()[1] * 0.04, f"  score > {cut:.5f}", rotation=90, va="bottom", ha="right", fontsize=10, color="0.25")
    a2.set(xscale="log", yscale="log", xlim=(0.6, 1e-5), xlabel="1 $-$ BDT score cut",
           ylabel=r"expected candidates, $N_Z=6\times10^{12}$")
    a2.set_ylim(1e3, 1e9)
    a2.legend(loc="upper right", ncol=2, fontsize=10)
    ts.save(fig, name or f"fom_{scen}_scan.png", out)


# ---------------------------------------------------------------- stacks
def stack_hist(frames, info, scen, cut, var, bins, window, names):
    """Same selection as scan.stacked: test partition (trained samples) scaled to N_Z, feed-down all events."""
    comps, raw, win = {}, {}, {}
    for name in names:
        f = frames[name]
        mask = scan.selected(f, scen) & (f.v5_bdt_score > cut).to_numpy()
        if var == "lb_cos_theta_p":
            mask &= f.lb_mass.between(*window).to_numpy()
        if name == "signal":
            mask &= (f.lb_truth_matched == 1).to_numpy()
        elif name in scan.BG:
            mask &= (f.lb_truth_matched != 1).to_numpy()
        frac = 1.0
        if name in tables.TRAINED:
            mask &= (f.v5_bdt_split == 2).to_numpy()
            frac = info[name]["split_fraction"]["2"]
        w = f.weight.to_numpy()[mask] / frac
        v = f[var].to_numpy()[mask]
        comps[name], _ = np.histogram(v, bins, weights=w)
        m = f.lb_mass.to_numpy()[mask]
        inw = (m >= window[0]) & (m <= window[1])
        win[name], raw[name] = w[inw].sum(), int(inw.sum())
    return comps, win, raw


def fig_stack(scen, var, feed, frames, info, ref, out, name, size, log=False):
    cut = ref["scenarios"][scen]["chosen_on_validation"]["score_cut"]
    window = tuple(ref["window_gev"])
    names = ("signal",) + scan.BG + (scan.FEED if feed else ())
    bins = np.linspace(4.7, 6.5, 37) if var == "lb_mass" else np.linspace(-1, 1, 21)
    comps, win, raw = stack_hist(frames, info, scen, cut, var, bins, window, names)
    labels = {k: ts.LABELS[k] + f"  {sci(win[k])}  ({raw[k]} MC)" for k in names}
    fig, ax = plt.subplots(figsize=size)
    ts.stack(ax, bins, comps, labels=labels)
    if var == "lb_mass":
        ax.axvspan(*window, color="0.5", alpha=0.10, lw=0)
        for e in window:
            ax.axvline(e, color="0.35", ls=":", lw=1)
        ax.set_xlabel(r"$m(p\pi^-\gamma)$ [GeV]")
        ax.set_ylabel(r"expected candidates / 50 MeV")
        ax.set_xlim(4.7, 6.5)
    else:
        ax.set_xlabel(r"$\cos\theta_p$ (reconstructed), $5.4<m(p\pi\gamma)<5.9$ GeV")
        ax.set_ylabel(r"expected candidates / 0.1")
        ax.set_xlim(-1, 1)
    if log:
        ax.set_yscale("log")
        top = sum(comps.values()).max()
        ax.set_ylim(top * 1e-4, top)
    else:
        ax.set_ylim(0, None)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3))
    small = size[0] < 8
    if small:  # scenario in the title, short label so the legend fits below it
        ts.label(ax, sub=f"score > {cut:.5f}, " + r"$N_Z=6\times10^{12}$")
        ax.set_title(SCEN_TEXT[scen], fontsize=12)
    else:
        ts.label(ax, sub=SCEN_TEXT[scen] + f", score > {cut:.5f}\n" + r"$N_Z=6\times10^{12}$; $Z\to q\bar q$ from test partition")
    handles, labs = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labs[::-1], loc="upper right", bbox_to_anchor=(1.0, 0.80 if small else 1.0),
              fontsize=9.5 if small else 10, title="expected in 5.4–5.9 GeV", title_fontsize=9.5 if small else 10)
    ts.headroom(ax, 2.3 if small else 1.5, log=log)
    ts.save(fig, name, out)


# ---------------------------------------------------------------- Armenteros plane
def draw_box(ax, box, color, label, ls="-"):
    for s in (1, -1):
        a0, a1 = sorted((s * box["abs_alpha_min"], s * box["abs_alpha_max"]))
        ax.add_patch(plt.Rectangle((a0, box["qt_min_gev"]), a1 - a0, box["qt_max_gev"] - box["qt_min_gev"],
                                   fill=False, ec=color, lw=1.8, ls=ls, label=label if s == 1 else None))


def fig_arm(frames, out, score_cut=0.99684, shape_score=0.9):
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.8), gridspec_kw={"wspace": 0.42})
    s = frames["signal"]; m = vdiag.sel(s, "signal", "lambda3", score_cut, "signal")
    h = axes[0].hist2d(s.arm_alpha[m], s.arm_qt[m], bins=[120, 80], range=[[-1, 1], [0, 0.25]], cmap="Reds", cmin=1)
    cb = fig.colorbar(h[3], ax=axes[0], pad=0.01, fraction=0.04)
    cb.set_label("MC candidates / bin", fontsize=11)
    axes[0].set(xlabel=r"Armenteros $\alpha$", ylabel=r"Armenteros $q_T$ [GeV]")
    ts.label(axes[0], sub=ts.LABELS["signal"] + f" truth-matched\nscore > {score_cut}," + r" $|\Delta m(p\pi)|\leq3$ MeV")
    cats = (("true $K^0_S\\to\\pi^+\\pi^-$ pair", ts.COLORS["zss"], lambda f: f.pair_parent_pdg == 310),
            ("true $\\Lambda\\to p\\pi^-$ pair", ts.COLORS["zcc"], lambda f: f.pair_parent_pdg == 3122),
            ("no common parent", "0.6", lambda f: ~f.pair_parent_pdg.isin([310, 3122])))
    for lab, color, fn in cats[::-1]:
        xs, ys = [], []
        for b in scan.BG:
            f = frames[b]; mm = vdiag.sel(f, b, "lambda3", shape_score, "background") & fn(f).to_numpy()
            xs.append(f.arm_alpha.to_numpy()[mm]); ys.append(f.arm_qt.to_numpy()[mm])
        x, y = np.concatenate(xs), np.concatenate(ys)
        axes[1].scatter(x, y, s=5, color=color, alpha=.7, lw=0, label=f"{lab}: {len(x)} MC")
    axes[1].set(xlabel=r"Armenteros $\alpha$", ylabel=r"Armenteros $q_T$ [GeV]")
    ts.label(axes[1], sub=ts.LABELS["background"] + f" non-matched\nscore > {shape_score}," + r" $|\Delta m(p\pi)|\leq3$ MeV")
    for ax in axes:
        draw_box(ax, scan.BOXES["narrow"], "black", "narrow veto (chosen)")
        draw_box(ax, scan.BOXES["broad"], ts.COLORS["lambda_pi0"], "broad veto", ls="--")
        ax.set_xlim(-1, 1); ax.set_ylim(0, 0.25)
    hd, lb = axes[1].get_legend_handles_labels()
    order = [2, 1, 0, 3, 4]
    axes[1].legend([hd[i] for i in order], [lb[i] for i in order], loc="upper center", bbox_to_anchor=(0.5, 0.76),
                   fontsize=9.5, markerscale=3, ncol=2, columnspacing=1.0)
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, 0.76), fontsize=9.5, ncol=2)
    ts.save(fig, "arm_plane.png", out)


# ---------------------------------------------------------------- veto variables
def fig_veto(frames, out, score_cut=0.99684, shape_score=0.9):
    fig, axes = plt.subplots(1, 2, figsize=ts.WIDE, gridspec_kw={"wspace": 0.18})
    samples = (("signal", "signal", "signal", score_cut, "-"),
               ("lambda_pi0", "lambda_pi0", "all", score_cut, "-"),
               ("lambda_eta", "lambda_eta", "all", score_cut, "-"))
    for var, ax, edge, win, mlab in (("d_pi0_all", axes[0], 0.3, scan.VETO_WINDOWS["pi0"], r"\pi^0"),
                                     ("d_eta_all", axes[1], 0.4, scan.VETO_WINDOWS["eta"], r"\eta")):
        bins = np.linspace(0, edge, 61)
        for key, name, kind, cut, ls in samples:
            f = frames[name]; mm = vdiag.sel(f, name, "lambda3_arm_narrow", cut, kind)
            v = f[var].to_numpy()[mm]
            ax.hist(v[np.isfinite(v)], bins, density=True, histtype="step", lw=1.8, ls=ls, color=ts.COLORS[key],
                    label=f"{ts.LABELS[key]}: {100 * np.mean(v > win):.1f}% pass")
        v = np.concatenate([frames[b][var].to_numpy()[vdiag.sel(frames[b], b, "lambda3_arm_narrow", shape_score, "background")]
                            for b in scan.BG])
        ax.hist(v[np.isfinite(v)], bins, density=True, histtype="stepfilled", alpha=0.25, color=ts.COLORS["background"],
                label=f"{ts.LABELS['background']} (score > {shape_score}): {100 * np.mean(v > win):.1f}% pass")
        ax.axvspan(0, win, color="0.5", alpha=0.15, lw=0, label=f"vetoed: < {1000 * win:.0f} MeV")
        ax.axvline(win, color="black", ls="--", lw=1.2)
        ax.set(xlabel=rf"min over same-hemisphere photons $|m(\gamma\gamma)-m_{{{mlab}}}|$ [GeV]",
               ylabel="normalised candidates", xlim=(0, edge))
        ts.label(ax, sub=f"score > {score_cut}," + r" $|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$ veto")
        ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.82), fontsize=9.5,
                  title="pass fraction includes no-partner candidates", title_fontsize=9)
        ts.headroom(ax, 1.9)
    ts.save(fig, "veto_variables.png", out)


# ---------------------------------------------------------------- gallery (backup)
import residual_background_v5 as resid  # noqa: E402

RESID_JSON = ts.REPO / "outputs/plots/stage2_v5_veto_diagnostics_20261007/residual_background_lambda3_arm_narrow.json"
CUT = 0.99684
SHAPE = 0.9
NZ = r"$N_Z=6\times10^{12}$"
PDG_NAMES = {0: "unmatched", 11: r"$e$", 22: r"$\gamma$", 111: r"$\pi^0$", 113: r"$\rho^0$", 221: r"$\eta$", 223: r"$\omega$",
             331: r"$\eta'$", 310: r"$K^0_S$", 3122: r"$\Lambda$", 3212: r"$\Sigma^0$", 3214: r"$\Sigma^{*0}$",
             3224: r"$\Sigma^{*+}$", 3114: r"$\Sigma^{*-}$", 3312: r"$\Xi^-$", 3322: r"$\Xi^0$", 4122: r"$\Lambda_c^+$",
             5122: r"$\Lambda_b^0$", 5132: r"$\Xi_b^-$", 5232: r"$\Xi_b^0$", 5: r"$b$ quark", 2212: r"$p$",
             1: r"$d$ quark", 2: r"$u$ quark", 3: r"$s$ quark", 4: r"$c$ quark", 21: "gluon", 511: r"$B^0$", 521: r"$B^+$",
             531: r"$B^0_s$", 411: r"$D^+$", 421: r"$D^0$", 431: r"$D_s^+$", 102134: r"$\Lambda(1520)$", 3124: r"$\Lambda(1520)$"}
GAL_SAMPLES = (("signal", "signal", CUT), ("lambda_pi0", "all", CUT), ("lambda_eta", "all", CUT))


def pdg_name(code):
    return PDG_NAMES.get(abs(int(code)), f"PDG {abs(int(code))}")


def bkg_concat(frames, scen, cut, col):
    return np.concatenate([frames[b][col].to_numpy()[vdiag.sel(frames[b], b, scen, cut, "background")] for b in scan.BG])


def gal_lambda_mass(frames, out):
    from v5_stage2_tables import LAMBDA_MASS
    bins = np.linspace(-12.5, 12.5, 51)
    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    for key, kind, cut in GAL_SAMPLES:
        f = frames[key]; m = vdiag.sel(f, key, "baseline", cut, kind)
        d = 1000 * (f.lb_lambda_mass.to_numpy()[m] - LAMBDA_MASS)
        ax.hist(d, bins, density=True, histtype="step", lw=1.8, color=ts.COLORS[key],
                label=f"{ts.LABELS[key]}: {100 * np.mean(np.abs(d) <= 3):.1f}% within 3 MeV")
    d = 1000 * (bkg_concat(frames, "baseline", SHAPE, "lb_lambda_mass") - LAMBDA_MASS)
    ax.hist(d, bins, density=True, histtype="stepfilled", alpha=0.25, color=ts.COLORS["background"],
            label=f"{ts.LABELS['background']} (score > {SHAPE}): {100 * np.mean(np.abs(d) <= 3):.1f}%")
    for e in (-3, 3):
        ax.axvline(e, color="black", ls="--", lw=1.2)
    ax.set(xlabel=r"$m(p\pi^-)-m_\Lambda$ [MeV] (vertex-fitted)", ylabel="normalised candidates / 0.5 MeV", xlim=(-12.5, 12.5))
    ts.label(ax, sub=f"score > {CUT}, Stage 1 window " + r"$\pm12.5$ MeV; dashed: $\pm3$ MeV cut")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.84), fontsize=10)
    ts.headroom(ax, 1.6)
    ts.save(fig, "gal_sel_lambda_mass.png", out)


def gal_arm(frames, out, key):
    f = frames[key] if key != "zbb" else frames["zbb"]
    kind, cut, cmap = {"signal": ("signal", CUT, "Reds"), "zbb": ("background", SHAPE, "Blues"),
                       "lambda_eta": ("all", CUT, "RdPu")}[key]
    m = vdiag.sel(f, key, "lambda3", cut, kind)
    a, q = f.arm_alpha.to_numpy()[m], f.arm_qt.to_numpy()[m]
    nb = scan.BOXES["narrow"]
    inbox = (np.abs(a) >= nb["abs_alpha_min"]) & (np.abs(a) <= nb["abs_alpha_max"]) & (q >= nb["qt_min_gev"]) & (q <= nb["qt_max_gev"])
    fig, ax = plt.subplots(figsize=(8.4, 5.4))
    bins = [120, 80] if len(a) > 5000 else [60, 40]
    h = ax.hist2d(a, q, bins=bins, range=[[-1, 1], [0, 0.25]], cmap=cmap, cmin=1)
    cb = fig.colorbar(h[3], ax=ax, pad=0.01, fraction=0.045); cb.set_label("MC candidates / bin", fontsize=11)
    draw_box(ax, nb, "black", f"narrow veto: removes {100 * inbox.mean():.1f}%")
    draw_box(ax, scan.BOXES["broad"], ts.COLORS["lambda_pi0"], "broad veto", ls="--")
    ax.set(xlabel=r"Armenteros $\alpha$", ylabel=r"Armenteros $q_T$ [GeV]", xlim=(-1, 1), ylim=(0, 0.25))
    what = {"signal": ts.LABELS["signal"] + " truth-matched", "zbb": ts.LABELS["zbb"] + " non-matched",
            "lambda_eta": ts.LABELS["lambda_eta"] + " (all selected)"}[key]
    ts.label(ax, sub=f"{what}, " + f"{len(a):,}".replace(",", "\u2009") + f" MC\nscore > {cut}, " + r"$|\Delta m(p\pi)|\leq3$ MeV, no $K^0_S$ veto")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.74), fontsize=10, ncol=2)
    ts.save(fig, f"gal_sel_arm_{key}.png", out)
    return what, cut


def gal_veto(frames, out, var):
    edge, win, mlab, tag = {"d_pi0_all": (0.5, scan.VETO_WINDOWS["pi0"], r"\pi^0", "pi0"),
                            "d_eta_all": (1.0, scan.VETO_WINDOWS["eta"], r"\eta", "eta")}[var]
    bins = np.linspace(0, edge, 51)
    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    for key, kind, cut in GAL_SAMPLES:
        f = frames[key]; v = f[var].to_numpy()[vdiag.sel(f, key, "lambda3_arm_narrow", cut, kind)]
        ax.hist(v[np.isfinite(v)], bins, weights=np.full(np.isfinite(v).sum(), 1 / len(v)), histtype="step", lw=1.8,
                color=ts.COLORS[key], label=f"{ts.LABELS[key]}: {100 * np.mean(v > win):.1f}% pass, {100 * np.mean(~np.isfinite(v)):.0f}% no partner")
    v = bkg_concat(frames, "lambda3_arm_narrow", SHAPE, var)
    ax.hist(v[np.isfinite(v)], bins, weights=np.full(np.isfinite(v).sum(), 1 / len(v)), histtype="stepfilled", alpha=0.25,
            color=ts.COLORS["background"],
            label=f"{ts.LABELS['background']} (score > {SHAPE}): {100 * np.mean(v > win):.1f}% pass, {100 * np.mean(~np.isfinite(v)):.0f}% no partner")
    ax.axvspan(0, win, color="0.5", alpha=0.15, lw=0); ax.axvline(win, color="black", ls="--", lw=1.2)
    ax.set_yscale("log")
    ax.set(xlabel=rf"min over same-hemisphere photons $|m(\gamma\gamma)-m_{{{mlab}}}|$ [GeV]",
           ylabel="fraction of candidates / bin", xlim=(0, edge))
    ts.label(ax, sub=f"score > {CUT}," + r" $|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$ veto; " + f"vetoed below {1000 * win:.0f} MeV")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.84), fontsize=9.5)
    ts.headroom(ax, 1.25, log=True)
    ts.save(fig, f"gal_sel_veto_{tag}_log.png", out)


def gal_partners(frames, out):
    bins = np.arange(-0.5, 20.5, 1)
    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    for key, kind, cut in GAL_SAMPLES:
        f = frames[key]; v = f.n_partner_all.to_numpy()[vdiag.sel(f, key, "lambda3_arm_narrow", cut, kind)]
        ax.hist(np.clip(v, 0, 19), bins, density=True, histtype="step", lw=1.8, color=ts.COLORS[key],
                label=f"{ts.LABELS[key]}: mean {v.mean():.2f}")
    v = bkg_concat(frames, "lambda3_arm_narrow", SHAPE, "n_partner_all")
    ax.hist(np.clip(v, 0, 19), bins, density=True, histtype="stepfilled", alpha=0.25, color=ts.COLORS["background"],
            label=f"{ts.LABELS['background']} (score > {SHAPE}): mean {v.mean():.2f}")
    ax.set(xlabel=r"same-hemisphere photon partners of the signal photon (last bin: $\geq19$)",
           ylabel="normalised candidates", xlim=(-0.5, 19.5))
    ts.label(ax, sub=f"score > {CUT}," + r" $|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$ veto")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.84), fontsize=10)
    ts.headroom(ax, 1.6)
    ts.save(fig, "gal_sel_n_partners.png", out)


def gal_residual(frames, info, out):
    ref = json.loads(RESID_JSON.read_text())
    res, subs = {}, {}
    for b in scan.BG:
        f = frames[b]; frac = info[b]["split_fraction"]["1"] + info[b]["split_fraction"]["2"]
        m = (scan.selected(f, "lambda3_arm_narrow") & (f.v5_bdt_score > CUT).to_numpy()
             & (f.lb_truth_matched != 1).to_numpy() & f.v5_bdt_split.isin([1, 2]).to_numpy())
        sub = f[m]; cat = resid.category(sub); w = sub.weight.to_numpy() / frac
        win = sub.lb_mass.between(5.4, 5.9).to_numpy()
        res[b] = {c: (float(w[cat == c].sum()), int((cat == c).sum()), float(w[(cat == c) & win].sum()), int(((cat == c) & win).sum()))
                  for c in resid.CATS}
        subs[b] = sub
        for c in resid.CATS:
            r = ref["samples"][b][c]
            if r["raw_fit_range"] != res[b][c][1] or not np.isclose(r["expected_fit_range"], res[b][c][0], rtol=1e-9):
                sys.exit(f"residual cross-check failed: {b} {c}")
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2), sharey=True, gridspec_kw={"wspace": 0.05})
    y = np.arange(len(resid.CATS))[::-1]
    for ax, i, title in ((axes[0], 0, "4.7–6.5 GeV (fit range)"), (axes[1], 2, "5.4–5.9 GeV (signal window)")):
        left = np.zeros(len(y))
        for b in scan.BG:
            v = np.array([res[b][c][i] for c in resid.CATS]) / 1e3
            ax.barh(y, v, left=left, color=ts.COLORS[b], alpha=0.85, label=ts.LABELS[b], height=0.7)
            left += v
        for yy, c, tot in zip(y, resid.CATS, left):
            raw = sum(res[b][c][i + 1] for b in scan.BG)
            if raw:
                ax.text(tot, yy, f"  {raw} MC", va="center", fontsize=10)
        ax.set_xlabel(f"expected candidates [$10^3$], {NZ}"); ax.set_title(title, fontsize=12)
        ax.set_xlim(0, left.max() * 1.35 if left.max() > 0 else 1)
    labels = {"Lb -> Sigma0(*) gamma": r"$\Lambda_b\to\Sigma^{0(*)}\gamma$", "other Lb partial": r"other $\Lambda_b$ partial",
              "photon from pi0": r"$\gamma$ from $\pi^0$", "photon from eta": r"$\gamma$ from $\eta$", "K0S pair": r"$K^0_S$ pair",
              "Lambda + other photon": r"$\Lambda$ + other $\gamma$", "other": "other"}
    axes[0].set_yticks(y, [labels[c] for c in resid.CATS])
    axes[1].legend(loc="center right", fontsize=10)
    fig.suptitle(f"{ts.DETECTOR}: non-matched background at the baseline (score > {CUT}, " + r"$|\Delta m(p\pi)|\leq3$ MeV, narrow $K^0_S$ veto)",
                 fontsize=12, y=1.0)
    ts.save(fig, "gal_sel_residual_categories.png", out)
    # parents of the photon and of the Lambda (all three species, raw MC in the fit range)
    sub = pd.concat([subs[b].assign(_w=subs[b].weight / (info[b]["split_fraction"]["1"] + info[b]["split_fraction"]["2"]))
                     for b in scan.BG])
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2), gridspec_kw={"wspace": 0.35})
    for ax, col, title in ((axes[0], "photon_parent_pdg", r"parent of the chosen photon"),
                           (axes[1], "lambda_parent_pdg", r"parent of the $\Lambda$ ($p\pi^-$ pair)")):
        codes = sub[col].abs().to_numpy()
        u, n = np.unique(codes, return_counts=True)
        order = np.argsort(n)[::-1][:9]
        yy = np.arange(len(order))[::-1]
        ax.barh(yy, n[order], color=ts.COLORS["background"], alpha=0.85, height=0.7)
        for k, o in zip(yy, order):
            ax.text(n[o], k, f"  {n[o]}", va="center", fontsize=10)
        ax.set_yticks(yy, [pdg_name(u[o]) for o in order]); ax.set_xlim(0, n.max() * 1.25)
        ax.set_xlabel("non-matched MC candidates (4.7–6.5 GeV)"); ax.set_title(title, fontsize=12)
    fig.suptitle(f"{ts.DETECTOR}: " + r"$Z\to b\bar b+c\bar c+s\bar s$" + f" at the baseline, {len(sub)} MC candidates (validation + test)",
                 fontsize=12, y=1.0)
    ts.save(fig, "gal_sel_residual_parents.png", out)
    return len(sub)


TEX_SUBS = (("m(pπγ)", r"$m(p\pi\gamma)$"), ("m(pπ) − m_Λ", r"$m(p\pi)-m_\Lambda$"), ("|Δm(pπ)| ≤ 3 MeV", r"$|\Delta m(p\pi)|\leq3$ MeV"),
            ("±12.5", r"$\pm12.5$"), ("Λη/Λπ⁰", r"$\Lambda\eta$/$\Lambda\pi^0$"), ("Λπ⁰", r"$\Lambda\pi^0$"), ("Λη", r"$\Lambda\eta$"),
            ("cos θp", r"$\cos\theta_p$"), ("K⁰S", r"$K^0_S$"), ("α–q_T", r"$\alpha$--$q_T$"), ("p π⁻", r"$p\pi^-$"),
            ("m_pi0", r"$m_{\pi^0}$"), ("m_eta", r"$m_\eta$"), ("Λ", r"$\Lambda$"), ("4.7–6.5", "4.7--6.5"), ("5.4–5.9", "5.4--5.9"),
            ("_", r"\_"))


def latex_safe(t):
    """Unicode/plain physics notation -> pdflatex text; leaves existing $...$ math untouched."""
    parts = t.split("$")
    for i in range(0, len(parts), 2):  # even parts are outside math
        for a, b in TEX_SUBS:
            parts[i] = parts[i].replace(a, b) if a != "_" else parts[i]
        # underscores outside the math inserted above
        seg = parts[i].split("$")
        parts[i] = "$".join(x.replace("_", r"\_") if j % 2 == 0 else x for j, x in enumerate(seg))
    return "$".join(parts)


def gallery(frames, info, ref, out):
    man = []
    window = r"$5.4<m(p\pi\gamma)<5.9$ GeV"
    for scen in scan.SCENARIOS:
        t = SCEN_TEXT[scen]
        fig_scan(scen, frames, info, ref, out, name=f"gal_sel_{scen}_scan.png")
        man.append({"file": f"gal_sel_{scen}_scan.png", "title": f"Score scan: {scen}",
                    "caption": f"FoM and expected yields in {window} vs BDT score cut ({t}); validation chooses, test quotes; {NZ}."})
        for name, var, feed, log, title, cap in (
                ("mass_feeddown", "lb_mass", True, False, "Mass with feed-down", "m(pπγ) stack incl. Λη/Λπ⁰ feed-down"),
                ("mass_feeddown_log", "lb_mass", True, True, "Mass with feed-down (log)", "m(pπγ) stack incl. feed-down, log scale"),
                ("mass_zqq", "lb_mass", False, False, r"Mass, $Z\to q\bar q$ only", "m(pπγ) stack, signal and Zbb/Zcc/Zss only"),
                ("costhetap_feeddown", "lb_cos_theta_p", True, False, r"$\cos\theta_p$ in the window",
                 f"reconstructed cos θp in 5.4–5.9 GeV incl. feed-down")):
            fn = f"gal_sel_{scen}_{name}.png"
            fig_stack(scen, var, feed, frames, info, ref, out, fn, (10.0, 5.6), log=log)
            man.append({"file": fn, "title": f"{title}: {scen}",
                        "caption": f"{cap} at score > {CUT} ({t}); trained samples from the test partition, {NZ}."})
        print(f"[gallery] {scen}", flush=True)
    gal_lambda_mass(frames, out)
    man.append({"file": "gal_sel_lambda_mass.png", "title": r"$\Lambda$ mass after the BDT",
                "caption": f"Vertex-fitted m(pπ) − m_Λ at score > {CUT} within the Stage 1 ±12.5 MeV window: signal, Λπ⁰, Λη and Zqq background (score > {SHAPE}); unit-normalised."})
    for key in ("signal", "zbb", "lambda_eta"):
        what, cut = gal_arm(frames, out, key)
        man.append({"file": f"gal_sel_arm_{key}.png", "title": f"Armenteros plane: {key}",
                    "caption": f"Armenteros α–q_T of {what} at score > {cut}, |Δm(pπ)| ≤ 3 MeV, before any K⁰S veto; MC counts."})
    for var, tag in (("d_pi0_all", "pi0"), ("d_eta_all", "eta")):
        gal_veto(frames, out, var)
        man.append({"file": f"gal_sel_veto_{tag}_log.png", "title": f"{tag} veto variable (log)",
                    "caption": f"Closest same-hemisphere photon-pair mass to m_{tag} for signal, Λπ⁰, Λη (score > {CUT}) and Zqq background (score > {SHAPE}), narrow K⁰S veto applied; fraction of candidates, candidates without partner counted in the pass fraction."})
    gal_partners(frames, out)
    man.append({"file": "gal_sel_n_partners.png", "title": "Photon-partner multiplicity",
                "caption": f"Number of same-hemisphere photon partners of the signal photon, baseline selection (background at score > {SHAPE}); unit-normalised."})
    n = gal_residual(frames, info, out)
    man.append({"file": "gal_sel_residual_categories.png", "title": "Residual background composition",
                "caption": f"Truth categories of the non-matched Zbb/Zcc/Zss candidates at the baseline (validation + test, {n} MC), expected yields for {NZ}; numbers are MC counts."})
    man.append({"file": "gal_sel_residual_parents.png", "title": "Residual background: photon and Λ parents",
                "caption": f"PDG parent of the chosen photon and of the p π⁻ pair for the {n} non-matched baseline background MC candidates (validation + test, 4.7–6.5 GeV); MC counts."})
    for e in man:  # pdflatex-safe titles and captions
        e["title"], e["caption"] = latex_safe(e["title"]), latex_safe(e["caption"])
    (out / "gallery_selection.json").write_text(json.dumps(man, indent=1, ensure_ascii=False) + "\n")
    return man


FIGURES = ("fom_baseline_scan", "fom_lambda3_arm_narrow_scan", "fom_baseline_mass_zqq_only", "fom_lambda3_mass_zqq_only",
           "fom_lambda3_arm_broad_mass_zqq_only", "fom_lambda3_arm_narrow_mass_with_feeddown",
           "fom_lambda3_arm_narrow_costhetap_with_feeddown", "arm_plane", "veto_variables")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", action="append", choices=FIGURES, help="make only this figure (repeatable)")
    ap.add_argument("--output-dir", type=Path, default=ts.FIGDIR)
    ap.add_argument("--gallery", action="store_true", help="make only the backup gallery (gal_sel_*.png + gallery_selection.json)")
    args = ap.parse_args()
    t0 = time.time()
    frames, info = load()
    ref = json.loads(FOM_JSON.read_text())
    for line in cross_check(frames, info, ref):
        print("[check ok]", line)
    if args.gallery:
        man = gallery(frames, info, ref, Path(args.output_dir))
        print(f"[gallery] {len(man)} figures  ({time.time() - t0:.0f} s)")
        return
    todo = args.only or FIGURES
    for name in todo:
        if name.endswith("_scan"):
            fig_scan(name[4:-5], frames, info, ref, args.output_dir)
        elif name.endswith("_mass_zqq_only"):
            fig_stack(name[4:-len("_mass_zqq_only")], "lb_mass", False, frames, info, ref, args.output_dir,
                      name + ".png", ts.SINGLE)
        elif name == "fom_lambda3_arm_narrow_mass_with_feeddown":
            fig_stack("lambda3_arm_narrow", "lb_mass", True, frames, info, ref, args.output_dir, name + ".png", (10.0, 5.6))
        elif name == "fom_lambda3_arm_narrow_costhetap_with_feeddown":
            fig_stack("lambda3_arm_narrow", "lb_cos_theta_p", True, frames, info, ref, args.output_dir, name + ".png", (7.6, 5.6))
        elif name == "arm_plane":
            fig_arm(frames, args.output_dir)
        elif name == "veto_variables":
            fig_veto(frames, args.output_dir)
        print(f"[done] {name}  ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
