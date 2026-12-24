#!/usr/bin/env python3
"""Signal lineshapes per calorimeter design (calo_emulation.h) for the radiative modes.

Inputs are the Stage-1 (and, for Lambda_b, Stage-2) outputs of
  config/studies/lbgamma_v5_calo_100k.yaml       Lb -> Lambda gamma, Lambda pi0, Lambda eta
  config/studies/bmumugamma_v5_calo_100k.yaml    Bs / B0 -> mu mu gamma
  config/studies/b2gammagamma_v5_calo_100k.yaml  Bs / B0 -> gamma gamma, B0 -> pi0 pi0
falling back to the 1k pilots where a 100k sample is not there yet. The script uses
whatever chunks exist and records the counts per sample.

Signal = truth-matched candidates. Lambda_b signal is taken after the v5 selection
(BDT score > 0.99684, |m(p pi) - m_Lambda| <= 3 MeV, narrow Armenteros veto) when the
Stage-2 outputs exist, otherwise after Stage 1 only (stated on the plots). mu mu gamma
and gamma gamma are after their Stage-1 selection (no BDT yet). Widths are IQR/1.35 of
the candidates in the storage window (4.5-6.5 GeV); they are robust to the tails and are
not fitted Gaussian sigmas. Every plot shows unit-normalised shapes unless stated.
"""
import argparse
import glob
import json
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "presentations/v5_sensitivity_talk_20261007/plots"))
import talk_style as ts  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

OUT = REPO / "outputs/studies"
MBS, MB0, MLB = 5.36693, 5.27966, 5.6196
DESIGNS = [d["name"] for d in json.loads((REPO / "config/calo_designs_v1.json").read_text())["designs"]]
MAIN = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
SCAN = [d for d in DESIGNS if d.startswith("scan_d")]
SCAN_MM = [int(d[len("scan_d"):]) for d in SCAN]
LABEL = {"nominal": "Delphes IDEA (nominal reco)", "idea_delphes": "IDEA, Delphes towers (emulated)",
         "idea_crystal": "IDEA crystal, 10 mm", "cld": "CLD Si-W, 5 mm", "allegro": "ALLEGRO LAr, 5 mm",
         "grainita": "GRAiNITA, 10 mm", "best": "best case, 5 mm"}
# study names per mode (100k study, 1k fallback); --table v3 switches to the v3 design table and its studies
STUDY = {"lb": ("lbgamma_v5_calo_100k", "lbgamma_v5_calo_pilot"), "mumu": ("bmumugamma_v5_calo_100k", None),
         "gg": ("b2gammagamma_v5_calo_100k", "b2gammagamma_v5_calo_pilot"), "kst": ("bkstgamma_v5_calo_100k", "bkstgamma_v5_calo_pilot")}
EXTRA_PANEL = "scan_d45"
TABLE = "v1"
COL = {"nominal": "black", "idea_delphes": "#555555", "idea_crystal": "#1f5fa8", "cld": "#e6a23c",
       "allegro": "#3a9d5d", "grainita": "#8e44ad", "best": "#c0392b"}


def configure(table, smoke=False):
    """Switch to a design table: v1 (default, the 2026-12-05 results) or v3 (config/calo_designs_v3.json, PI 2026-12-06)."""
    global DESIGNS, SCAN, SCAN_MM, STUDY, EXTRA_PANEL, TABLE
    TABLE = table
    if table == "v1":
        return
    DESIGNS = [d["name"] for d in json.loads((REPO / "config/calo_designs_v3.json").read_text())["designs"]]
    SCAN, SCAN_MM = [], []
    STUDY = {"lb": ("lbgamma_v5_calo_v3_100k", None), "mumu": ("sig_v5_calo_v3_mumu", None),
             "gg": ("sig_v5_calo_v3_gg", None), "kst": ("sig_v5_calo_v3_kst", None)}
    EXTRA_PANEL = "cld_ang4"
    if smoke:  # development: the 1k validation studies (*_smoke)
        STUDY = {k: (v[0] + "_smoke", None) for k, v in STUDY.items()}
    LABEL.update({"idea_crystal": "IDEA crystal, 10 mm, card angle", "cld": "CLD Si-W 15%, 5 mm", "allegro": "ALLEGRO LAr 7.5%, 5 mm",
                  "grainita": "GRAiNITA (ALFA card)", "best": "best case, 5 mm", "cld_ang4": "CLD, 4 mrad/sqrt(E)",
                  "cld_ang0p8": "CLD, 0.8 mrad/sqrt(E)", "allegro_ang4": "ALLEGRO, 4 mrad/sqrt(E)", "allegro_ang0p8": "ALLEGRO, 0.8 mrad/sqrt(E)"})
    COL.update({"cld_ang4": "#f0c987", "cld_ang0p8": "#b07a1a", "allegro_ang4": "#8fd1a6", "allegro_ang0p8": "#1f6b3a"})


def files(study, sample, stage="stage1"):
    if study is None:
        return []
    f = sorted(glob.glob(str(OUT / study / stage / sample / "*.root")))
    return f


def read(paths, branches):
    parts = []
    for p in paths:
        with uproot.open(p) as f:
            t = f["events"]
            have = set(t.keys())
            parts.append(t.arrays([b for b in branches if b in have]))
    return ak.concatenate(parts) if parts else None


def width(m):
    m = m[(m > 4.5) & (m < 6.5)]
    if len(m) < 20:
        return np.nan, np.nan, len(m)
    q25, q50, q75 = np.percentile(m, [25, 50, 75])
    return q50, (q75 - q25) / 1.35, len(m)


def mode_masses(study, sample, prefix, fallback_study=None, extra_mask=None):
    paths = files(study, sample) or (files(fallback_study, sample) if fallback_study else [])
    src = study if files(study, sample) else fallback_study
    br = [f"{prefix}_mass", f"{prefix}_truth_matched"] + [f"{prefix}_mass_calo_{d}" for d in DESIGNS] + \
         [f"{prefix}_gamma_nmerged_calo_{d}" for d in DESIGNS] + [f"{prefix}_gamma_vetomass_calo_{d}" for d in DESIGNS]
    a = read(paths, br)
    if a is None:
        return None
    flat = {k: ak.to_numpy(ak.flatten(a[k])) for k in a.fields}
    return {"source": src, "files": len(paths), "events": len(a), "arr": flat}


def lb_signal_selected():
    """Lambda_b signal after the v5 selection from Stage 2 (None if Stage 2 is missing)."""
    s2 = OUT / STUDY["lb"][0] / "stage2"
    if not list((s2 / "signal_physics").glob("*.root.stage2.json")):
        return None
    sys.path.insert(0, str(REPO / "studies/reconstruction"))
    import scan_v5_stage2_fom as scan
    import v5_stage2_tables as tables
    tables.BRANCHES = tables.BRANCHES + [f"lb_mass_calo_{d}" for d in DESIGNS if f"lb_mass_calo_{d}" not in tables.BRANCHES]
    out = {}
    for key in ("signal", "lambda_pi0", "lambda_eta"):
        f, info = tables.load_sample(key, stage2_dir=s2, workers=16, cache_dir=None)
        sel = scan.selected(f, "lambda3_arm_narrow") & (f.v5_bdt_score > 0.9968377223398316).to_numpy()
        if key == "signal":
            sel &= (f.lb_truth_matched == 1).to_numpy() & f.v5_bdt_split.isin([1, 2]).to_numpy()
        out[key] = {"n": int(sel.sum()), "files": int(f.source_file.nunique()),
                    "m": {d: f["lb_mass" if d == "nominal" else f"lb_mass_calo_{d}"].to_numpy()[sel] for d in ["nominal"] + DESIGNS}}
    return out


def metrics(arr, prefix, sel):
    res = {}
    for d in ["nominal"] + DESIGNS:
        m = arr[f"{prefix}_mass" if d == "nominal" else f"{prefix}_mass_calo_{d}"][sel]
        lost = float(np.mean(m < 0)) if len(m) else np.nan
        med, w, n = width(m[m > 0])
        res[d] = {"median_gev": med, "width_gev": w, "n": n, "lost": lost}
    return res


def overlay(ax, masses, designs, lo, hi, nb=70, label_fmt=None):
    e = np.linspace(lo, hi, nb + 1)
    for d in designs:
        m = masses[d]; m = m[(m > lo) & (m < hi)]
        if len(m) == 0:
            continue
        h, _ = np.histogram(m, e)
        ax.stairs(h / h.sum(), e, color=COL.get(d, "0.5"), lw=2.2 if d in ("nominal", "best") else 1.6,
                  ls="--" if d == "idea_delphes" else "-", label=label_fmt(d) if label_fmt else LABEL.get(d, d))


def separation(mbs, mb0):
    """(mu_Bs - mu_B0) / sigma_avg, and the fraction of each peak inside the other's +-Delta m/2 window."""
    half = 0.5 * (MBS - MB0)
    q = lambda m: (np.median(m), np.subtract(*np.percentile(m, [75, 25])) / 1.35)  # noqa: E731
    (a, sa), (b, sb) = q(mbs), q(mb0)
    return {"nsigma": (a - b) / np.sqrt(0.5 * (sa ** 2 + sb ** 2)),
            "bs_in_bs_window": float(np.mean(np.abs(mbs - MBS) < half)), "b0_in_bs_window": float(np.mean(np.abs(mb0 - MBS) < half)),
            "b0_in_b0_window": float(np.mean(np.abs(mb0 - MB0) < half)), "bs_in_b0_window": float(np.mean(np.abs(mbs - MB0) < half))}


def kstgamma_section(summary, out):
    """B0 -> K*0 gamma vs Bs -> anti-K*0 gamma per design (skipped if no outputs yet).

    Signal = truth-matched candidates with either K/pi assignment (bkstgamma_candidate_truth.h);
    the wrong-assignment fraction among them is recorded. 100k study first, else the 1k pilot.
    """
    sig = {}
    for s in ("bd2kstgamma", "bs2kstgamma"):
        d_ = mode_masses(STUDY["kst"][0], s, "bk", STUDY["kst"][1])
        if d_ is None:
            return
        a = d_["arr"]
        tm = a["bk_truth_matched"] == 1
        hyp = read(files(d_["source"], s), ["bk_truth_matched", "bk_hypothesis_correct"])
        hc = ak.to_numpy(ak.flatten(hyp["bk_hypothesis_correct"]))[tm]
        sig[s] = {d: a["bk_mass" if d == "nominal" else f"bk_mass_calo_{d}"][tm] for d in ["nominal"] + DESIGNS}
        m = metrics(a, "bk", tm)
        summary["modes"][s] = {"source": {"study": d_["source"], "files": d_["files"], "candidates": int(tm.sum()),
                                          "events_with_candidate": d_["events"],
                                          "wrong_hypothesis_fraction": float(1. - hc.mean()) if len(hc) else None},
                               "designs": m}
    summary["separation_kstgamma"] = {d: separation(sig["bs2kstgamma"][d][sig["bs2kstgamma"][d] > 0],
                                                    sig["bd2kstgamma"][d][sig["bd2kstgamma"][d] > 0])
                                      for d in ["nominal"] + DESIGNS}
    lo, hi = 4.8, 5.8
    fig, axs = plt.subplots(2, 4, figsize=(15, 7.2), sharex=True)
    sep = summary["separation_kstgamma"]
    for ax, d in zip(axs.flat, ["nominal"] + MAIN + [EXTRA_PANEL]):
        e = np.linspace(lo, hi, 61)
        for s, c, lab in (("bs2kstgamma", ts.COLORS["signal"], r"$B_s^0\to\bar K^{*0}\gamma$"),
                          ("bd2kstgamma", ts.COLORS["zbb"], r"$B^0\to K^{*0}\gamma$")):
            m = sig[s][d]; m = m[(m > lo) & (m < hi)]
            h, _ = np.histogram(m, e); ax.stairs(h / max(h.sum(), 1), e, color=c, lw=1.8, label=lab)
        ax.axvline(MBS, color=ts.COLORS["signal"], ls=":", lw=1); ax.axvline(MB0, color=ts.COLORS["zbb"], ls=":", lw=1)
        ax.set_title(LABEL.get(d, d.replace("scan_d", "IDEA res., ") + (" mm" if d.startswith("scan") else "")), fontsize=10)
        ax.text(0.03, 0.95, rf"$\Delta\mu/\bar\sigma={sep[d]['nsigma']:.2f}$" + "\n" +
                rf"$\varepsilon_{{B_s}}^{{\rm win}}={sep[d]['bs_in_bs_window']:.2f}$, $B^0$ in it {sep[d]['b0_in_bs_window']:.2f}",
                transform=ax.transAxes, va="top", fontsize=9)
        ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    axs[0, 0].legend(loc="upper right", fontsize=9)
    for ax in axs[1]: ax.set_xlabel(r"$m(K\pi\gamma)$ [GeV]")
    for ax in axs[:, 0]: ax.set_ylabel("unit-normalised")
    fig.suptitle(r"$B_{(s)}^0\to K^{*0}\gamma$ truth-matched (either $K/\pi$ assignment), Stage 1 selection; "
                 r"window = $\pm\Delta m/2$ = $\pm$44 MeV", fontsize=12)
    fig.tight_layout(); ts.save(fig, "kstgamma_bs_b0_designs.png", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", choices=["v1", "v3"], default="v1", help="design table (v1: the 2026-12-05 results)")
    ap.add_argument("--output-dir", type=Path)
    ap.add_argument("--smoke", action="store_true", help="v3 only: run on the 1k *_smoke validation studies (development)")
    args = ap.parse_args()
    configure(args.table, args.smoke)
    out = args.output_dir or REPO / ("presentations/calo_designs_20261205/figures" if args.table == "v1"
                                     else "presentations/calo_designs_v3_20261206/figures")
    out.mkdir(parents=True, exist_ok=True)
    summary = {"designs": json.loads((REPO / f"config/calo_designs_{args.table}.json").read_text())["designs"], "modes": {}, "table": args.table}

    # ---------- Lambda_b ----------
    lbsel = lb_signal_selected()
    lb1 = mode_masses(STUDY["lb"][0], "signal_physics", "lb", STUDY["lb"][1])
    if lbsel:
        lb_m = {d: 1. * v for d, v in lbsel["signal"]["m"].items()}
        lb_note = f"after v5 selection (BDT, $\\Lambda$ window, Armenteros), {lbsel['signal']['n']:,} cand."
        src = {"stage": "stage2", "candidates": lbsel["signal"]["n"], "files": lbsel["signal"]["files"]}
    else:
        tm = lb1["arr"]["lb_truth_matched"] == 1
        lb_m = {d: lb1["arr"]["lb_mass" if d == "nominal" else f"lb_mass_calo_{d}"][tm] for d in ["nominal"] + DESIGNS}
        lb_note = f"Stage 1 only (no BDT yet), {int(tm.sum()):,} cand."
        src = {"stage": "stage1", "candidates": int(tm.sum()), "files": lb1["files"], "study": lb1["source"]}
    summary["modes"]["lb2lgamma"] = {"source": src, "designs": {d: dict(zip(("median_gev", "width_gev", "n"), width(m[m > 0])))
                                                                  for d, m in lb_m.items()}}

    # ---------- mu mu gamma / gamma gamma ----------
    mm = {s: mode_masses(STUDY["mumu"][0], s, "bs", STUDY["mumu"][1]) for s in ("bs2mumugamma", "bd2mumugamma")}
    gg = {s: mode_masses(STUDY["gg"][0], s, "gg", STUDY["gg"][1]) for s in
          ("bs2gammagamma", "bd2gammagamma", "bd2pi0pi0")}
    sig = {}
    for name, d_ in (("bs2mumugamma", mm["bs2mumugamma"]), ("bd2mumugamma", mm["bd2mumugamma"]),
                     ("bs2gammagamma", gg["bs2gammagamma"]), ("bd2gammagamma", gg["bd2gammagamma"])):
        if d_ is None:
            continue
        pre = "bs" if "mumu" in name else "gg"
        tm = d_["arr"][f"{pre}_truth_matched"] == 1
        sig[name] = {d: d_["arr"][f"{pre}_mass" if d == "nominal" else f"{pre}_mass_calo_{d}"][tm] for d in ["nominal"] + DESIGNS}
        summary["modes"][name] = {"source": {"study": d_["source"], "files": d_["files"], "candidates": int(tm.sum())},
                                  "designs": metrics(d_["arr"], pre, tm)}
    for pair, (a, b) in (("mumugamma", ("bs2mumugamma", "bd2mumugamma")), ("gammagamma", ("bs2gammagamma", "bd2gammagamma"))):
        if a in sig and b in sig:
            summary[f"separation_{pair}"] = {d: separation(sig[a][d][sig[a][d] > 0], sig[b][d][sig[b][d] > 0])
                                             for d in ["nominal"] + DESIGNS}
    if gg.get("bd2pi0pi0"):
        a = gg["bd2pi0pi0"]; ngen = 1000 * a["files"]
        fake = {}
        raw = gg["bd2pi0pi0"]  # events with at least one candidate in the window, per generated decay
        arrs = read(files(raw["source"], "bd2pi0pi0"), ["gg_mass"] + [f"gg_mass_calo_{d}" for d in DESIGNS])
        for d in ["nominal"] + DESIGNS:
            m = arrs["gg_mass" if d == "nominal" else f"gg_mass_calo_{d}"]
            fake[d] = {"bs_window": float(ak.sum(ak.sum(abs(m - MBS) < 0.1, axis=1) > 0) / ngen),
                       "b0_window": float(ak.sum(ak.sum(abs(m - MB0) < 0.1, axis=1) > 0) / ngen)}
        summary["bd2pi0pi0_fake_rate_per_generated"] = {"generated": ngen, "source": raw["source"], "designs": fake}

    # ---------- Lambda pi0 / Lambda eta: merging and vetoes (Stage 1) ----------
    fd = {}
    for s in ("lambda_pi0", "lambda_eta"):
        d_ = mode_masses(STUDY["lb"][0], s, "lb", STUDY["lb"][1])
        if d_ is None:
            continue
        r = {}
        for d in DESIGNS:
            m = d_["arr"][f"lb_mass_calo_{d}"]; nm = d_["arr"][f"lb_gamma_nmerged_calo_{d}"]
            vm = 1000. * d_["arr"][f"lb_gamma_vetomass_calo_{d}"]
            r[d] = {"merged": float(np.mean(nm >= 2)), "median_gev": float(np.median(m[(m > 4.5) & (m < 6.5)])),
                    "in_fit_range": float(np.mean((m > 4.7) & (m < 6.5))),
                    "pi0_veto": float(np.mean(np.abs(vm - 134.98) < 20.)), "eta_veto": float(np.mean(np.abs(vm - 547.86) < 50.))}
        m0 = d_["arr"]["lb_mass"]
        r["nominal"] = {"median_gev": float(np.median(m0[(m0 > 4.5) & (m0 < 6.5)])), "in_fit_range": float(np.mean((m0 > 4.7) & (m0 < 6.5)))}
        fd[s] = r
        summary["modes"][s] = {"source": {"study": d_["source"], "files": d_["files"], "candidates": int(len(m0))}, "designs": r}

    # ================= figures =================
    # 1. Lambda_b signal per design
    fig, (a1, a2) = plt.subplots(1, 2, figsize=ts.WIDE, gridspec_kw={"width_ratios": [1.35, 1]})
    overlay(a1, lb_m, ["nominal"] + MAIN, 5.2, 6.05)
    a1.set(xlabel=r"$m(p\pi\gamma)$ [GeV]", ylabel="candidates (unit-normalised)"); ts.headroom(a1, 1.9)
    a1.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 0.84), ncol=2)
    ts.label(a1, sub=r"$\Lambda_b\to\Lambda\gamma$ truth-matched, " + lb_note)
    ws = summary["modes"]["lb2lgamma"]["designs"]
    names = ["nominal"] + MAIN
    a2.barh(range(len(names)), [1000 * ws[d]["width_gev"] for d in names], color=[COL[d] for d in names])
    for i, d in enumerate(names):
        a2.text(1000 * ws[d]["width_gev"] + 2, i, f"{1000 * ws[d]['width_gev']:.0f}", va="center", fontsize=10)
    a2.set_yticks(range(len(names)), [LABEL[d] for d in names], fontsize=10); a2.invert_yaxis()
    a2.set(xlabel=r"mass width IQR/1.35 [MeV]"); a2.set_xlim(0, 1.25 * max(1000 * ws[d]["width_gev"] for d in names))
    ts.save(fig, "lb_signal_designs.png", out)

    # 2. mu mu gamma and gamma gamma: Bs vs B0 per design (small multiples)
    for pair, (a, b), lo, hi, xl in (("mumugamma", ("bs2mumugamma", "bd2mumugamma"), 4.8, 5.8, r"$m(\mu\mu\gamma)$ [GeV]"),
                                    ("gammagamma", ("bs2gammagamma", "bd2gammagamma"), 4.6, 6.0, r"$m(\gamma\gamma)$ [GeV]")):
        if a not in sig or b not in sig:
            continue
        fig, axs = plt.subplots(2, 4, figsize=(15, 7.2), sharex=True)
        sep = summary[f"separation_{pair}"]
        for ax, d in zip(axs.flat, ["nominal"] + MAIN + [EXTRA_PANEL]):
            e = np.linspace(lo, hi, 61)
            for s, c, lab in ((a, ts.COLORS["signal"], r"$B_s^0$"), (b, ts.COLORS["zbb"], r"$B^0$")):
                m = sig[s][d]; m = m[(m > lo) & (m < hi)]
                h, _ = np.histogram(m, e); ax.stairs(h / max(h.sum(), 1), e, color=c, lw=1.8, label=lab)
            ax.axvline(MBS, color=ts.COLORS["signal"], ls=":", lw=1); ax.axvline(MB0, color=ts.COLORS["zbb"], ls=":", lw=1)
            ax.set_title(LABEL.get(d, d.replace("scan_d", "IDEA res., ") + (" mm" if d.startswith("scan") else "")), fontsize=10)
            ax.text(0.03, 0.95, rf"$\Delta\mu/\bar\sigma={sep[d]['nsigma']:.2f}$" + "\n" +
                    rf"$\varepsilon_{{B_s}}^{{\rm win}}={sep[d]['bs_in_bs_window']:.2f}$, $B^0$ in it {sep[d]['b0_in_bs_window']:.2f}",
                    transform=ax.transAxes, va="top", fontsize=9)
            ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
        axs[0, 0].legend(loc="upper right", fontsize=10)
        for ax in axs[1]: ax.set_xlabel(xl)
        for ax in axs[:, 0]: ax.set_ylabel("unit-normalised")
        fig.suptitle(("$B_{(s)}^0\\to\\mu\\mu\\gamma$" if pair == "mumugamma" else "$B_{(s)}^0\\to\\gamma\\gamma$") +
                     " truth-matched, Stage 1 selection; window = $\\pm\\Delta m/2$ = $\\pm$44 MeV around each mass", fontsize=12)
        fig.tight_layout(); ts.save(fig, f"{pair}_bs_b0_designs.png", out)

    # 3. summary: width per mode per design
    modes = [m for m in ("lb2lgamma", "bs2mumugamma", "bd2mumugamma", "bs2gammagamma", "bd2gammagamma") if m in summary["modes"]]
    mlab = {"lb2lgamma": r"$\Lambda_b\to\Lambda\gamma$", "bs2mumugamma": r"$B_s\to\mu\mu\gamma$", "bd2mumugamma": r"$B^0\to\mu\mu\gamma$",
            "bs2gammagamma": r"$B_s\to\gamma\gamma$", "bd2gammagamma": r"$B^0\to\gamma\gamma$"}
    fig, ax = plt.subplots(figsize=(12, 4.8))
    names = ["nominal"] + MAIN; w = 0.8 / len(names)
    for j, d in enumerate(names):
        ax.bar(np.arange(len(modes)) + (j - len(names) / 2 + 0.5) * w,
               [1000 * summary["modes"][m]["designs"][d]["width_gev"] for m in modes], w, color=COL[d], label=LABEL[d])
    ax.axhline(1000 * (MBS - MB0), color="0.3", ls="--", lw=1); ax.text(len(modes) - 0.5, 1000 * (MBS - MB0) + 3, r"$m_{B_s}-m_{B^0}$ = 87 MeV", ha="right", fontsize=10)
    ax.set_xticks(range(len(modes)), [mlab[m] for m in modes]); ax.set_ylabel("signal mass width IQR/1.35 [MeV]")
    ax.legend(ncol=4, fontsize=9, loc="upper left"); ts.headroom(ax, 1.4)
    ts.save(fig, "summary_width_designs.png", out)

    # 4. merging scan: Lambda pi0 and B0 -> pi0 pi0 (v1 only: the scan_d* rows are not in v3)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 4.8))
    if not SCAN:
        plt.close(fig); fig = None
    if fig is not None and "lambda_pi0" in fd:
        r = fd["lambda_pi0"]
        a1.plot(SCAN_MM, [r[d]["merged"] for d in SCAN], "o-", ms=6, color=ts.COLORS["lambda_pi0"], label=r"$\Lambda\pi^0$: candidate neutral is a merged $\pi^0$")
        a1.plot(SCAN_MM, [r[d]["pi0_veto"] for d in SCAN], "s--", ms=6, color=ts.COLORS["lambda_pi0"], mfc="white", label=r"$\pi^0$ veto on own resolved sibling ($\pm$20 MeV)")
        a1.axhline(r["idea_delphes"]["merged"], color="0.4", ls=":", lw=1.2); a1.text(46, r["idea_delphes"]["merged"] + 0.01, "Delphes towers", ha="right", fontsize=9, color="0.3")
        a1b = a1.twinx(); a1b.plot(SCAN_MM, [1000 * r[d]["median_gev"] for d in SCAN], "^-", ms=6, color=ts.COLORS["signal"])
        a1b.set_ylabel(r"$\Lambda\pi^0$ median mass [MeV]", color=ts.COLORS["signal"]); a1b.tick_params(axis="y", colors=ts.COLORS["signal"])
        a1.set(xlabel="merge distance at ECAL [mm]", ylabel="fraction of candidates"); a1.set_ylim(0, 0.75); a1.set_xlim(0, 48)
        a1.legend(loc="upper left", fontsize=9, bbox_to_anchor=(0, 0.86)); ts.label(a1, sub=r"$\Lambda_b\to\Lambda\pi^0$, Stage 1, all candidates")
    if fig is not None and "bd2pi0pi0_fake_rate_per_generated" in summary:
        fk = summary["bd2pi0pi0_fake_rate_per_generated"]["designs"]
        a2.plot(SCAN_MM, [100 * fk[d]["bs_window"] for d in SCAN], "o-", ms=6, color=ts.COLORS["signal"], label=r"in $B_s$ window ($\pm$100 MeV)")
        a2.plot(SCAN_MM, [100 * fk[d]["b0_window"] for d in SCAN], "s-", ms=6, color=ts.COLORS["zbb"], label=r"in $B^0$ window ($\pm$100 MeV)")
        a2.set(xlabel="merge distance at ECAL [mm]", ylabel=r"$\pi^0\pi^0$ faking $\gamma\gamma$ [% of gen.]")
        a2.set_ylim(0, None); ts.headroom(a2, 1.5); a2.set_xlim(0, 48); a2.legend(loc="upper left", fontsize=10, bbox_to_anchor=(0, 0.86))
        ts.label(a2, sub=rf"$B^0\to\pi^0\pi^0$ ($\pi^0\to\gamma\gamma$ forced), {summary['bd2pi0pi0_fake_rate_per_generated']['generated']:,} generated")
    if fig is not None:
        ts.save(fig, "merging_scan.png", out)

    # 5. vetoes per design (Lambda pi0, Lambda eta)
    if fd:
        fig, ax = plt.subplots(figsize=(10, 4.6))
        names = MAIN; x = np.arange(len(names))
        if "lambda_pi0" in fd:
            ax.bar(x - 0.2, [100 * fd["lambda_pi0"][d]["pi0_veto"] for d in names], 0.4, color=ts.COLORS["lambda_pi0"], label=r"$\Lambda\pi^0$: $\pi^0$ veto ($\pm$20 MeV)")
        if "lambda_eta" in fd:
            ax.bar(x + 0.2, [100 * fd["lambda_eta"][d]["eta_veto"] for d in names], 0.4, color=ts.COLORS["lambda_eta"], label=r"$\Lambda\eta$: $\eta$ veto ($\pm$50 MeV)")
        ax.set_xticks(x, [LABEL[d].replace(", ", "\n") for d in names], fontsize=10)
        ax.set_ylabel("feed-down candidates vetoed [%]"); ts.headroom(ax, 1.45); ax.legend(loc="upper left", bbox_to_anchor=(0, 0.86))
        ts.label(ax, sub="veto pairs the candidate photon with its own resolved $\\pi^0/\\eta$ sibling; Stage 1")
        ts.save(fig, "veto_designs.png", out)

    # 6. closure: nominal vs idea_delphes for every mode
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
    for ax, (mode, lo, hi, xl) in zip(axs, (("lb2lgamma", 5.0, 6.2, r"$m(p\pi\gamma)$"), ("bs2mumugamma", 4.8, 5.8, r"$m(\mu\mu\gamma)$"),
                                             ("bs2gammagamma", 4.6, 6.0, r"$m(\gamma\gamma)$"))):
        m = lb_m if mode == "lb2lgamma" else sig.get(mode)
        if m is None:
            ax.text(0.5, 0.5, "pending", transform=ax.transAxes, ha="center"); continue
        overlay(ax, m, ["nominal", "idea_delphes"], lo, hi)
        ds = summary["modes"][mode]["designs"]
        ax.text(0.97, 0.62, f"width: nominal {1000 * ds['nominal']['width_gev']:.0f} MeV\nemulated {1000 * ds['idea_delphes']['width_gev']:.0f} MeV",
                transform=ax.transAxes, ha="right", fontsize=10)
        ax.set(xlabel=xl + " [GeV]", ylabel="unit-normalised"); ts.headroom(ax, 1.6); ax.legend(loc="upper right", fontsize=9, bbox_to_anchor=(1, 0.86))
        ts.label(ax, sub=mlab[mode] + " truth-matched")
    ts.save(fig, "closure_idea_delphes.png", out)

    kstgamma_section(summary, out)
    (out.parent / "signal_designs_summary.json").write_text(json.dumps(summary, indent=1, default=float) + "\n")
    for mode, v in summary["modes"].items():
        if "width_gev" in next(iter(v["designs"].values()), {}):
            print(f"{mode:14s} {v['source']}: " + ", ".join(f"{d} {1000 * v['designs'][d]['width_gev']:.0f}" for d in ["nominal"] + MAIN))
    for pair in ("mumugamma", "gammagamma"):
        if f"separation_{pair}" in summary:
            print(pair, ", ".join(f"{d} {summary[f'separation_{pair}'][d]['nsigma']:.2f}" for d in ["nominal"] + MAIN))


if __name__ == "__main__":
    main()
