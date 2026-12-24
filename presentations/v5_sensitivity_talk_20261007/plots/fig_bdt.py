#!/usr/bin/env python3
"""Redraw the BDT figures of the v5 sensitivity talk in the common talk style.

Content is that of the frozen training outputs; only the presentation changes.
- feat_<name>.png: truth-matched signal vs the physically weighted Zbb+Zcc+Zss mixture,
  all Stage 1 training candidates (no BDT cut), unit-normalised, 50 bins over the
  0.5-99.5% quantiles of a 2.5% random subsample (same rule and seed as
  studies/reconstruction/plot_v5_bdt_signal_background_features.py). The legend quotes
  the binned single-feature AUC (best orientation) from the same histograms.
- correlation_{signal,background_mixture}_weighted.png: the frozen weighted Pearson
  matrices (model_complete/correlation_*_weighted.csv) of train_v5_weighted_bdt.py.
- roc_test_logx.png, score_test_expected.png: the frozen XGBoost model applied to the
  rebuilt test partition (train_v5_weighted_bdt.add_event_split, same seed and
  fractions), checked against the candidate count and test AUC in training_summary.json,
  as in studies/reconstruction/plot_v5_bdt_performance.py. Test scores are cached.

Usage: myenv/run python presentations/v5_sensitivity_talk_20261007/plots/fig_bdt.py [--only NAME ...]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import talk_style as ts  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, str(ts.REPO / "studies/reconstruction"))

BDT = Path("/tmp/rquaglia/v5_bdt_all_20261007")
MODEL = BDT / "model_complete"
DATASET = BDT / "prepared/v5_stage1_bdt_all_27features.parquet"
CACHE = Path("/tmp/rquaglia/fccee_lblgamma_study/talk_plot_cache")
FINAL_CUT = 0.99684  # chosen working point (fom_scan_20261007.json, lambda3_arm_narrow)

FEATURES_SHOWN = ["deltaE", "deltaP", "ft_B_associated", "ft_B_other", "ft_C_associated", "ft_C_other",
                  "ft_S_associated", "ft_S_other", "gamma_energy", "iso_R02_all_energy_over_gamma_E",
                  "iso_R02_all_n", "lambda0_iso_R02_charged_energy_over_lambda_E", "lambda0_iso_R02_charged_n",
                  "lambda_flight_xyz", "lambda_p", "lb_energy", "pion_d0sig"]

# x-axis label (with unit) and short matrix label for every training feature
XLABEL = {
    "gamma_energy": (r"$E_\gamma$ [GeV]", r"$E_\gamma$"),
    "gamma_eta": (r"$\eta_\gamma$", r"$\eta_\gamma$"),
    "lb_energy": (r"$E(\Lambda_b)$ [GeV]", r"$E(\Lambda_b)$"),
    "lb_eta": (r"$\eta(\Lambda_b)$", r"$\eta(\Lambda_b)$"),
    "pion_d0sig": (r"$d_0(\pi)/\sigma_{d_0}$", r"$d_0/\sigma\,(\pi)$"),
    "proton_d0sig": (r"$d_0(p)/\sigma_{d_0}$", r"$d_0/\sigma\,(p)$"),
    "lambda_d0sig_signed": (r"signed $d_0(\Lambda)/\sigma_{d_0}$", r"$d_0/\sigma\,(\Lambda)$"),
    "lambda_flight_xyz": (r"$\Lambda$ flight distance PV$\to$SV [mm]", r"$\Lambda$ flight"),
    "lambda_p": (r"$|\vec p(\Lambda)|$ [GeV]", r"$p(\Lambda)$"),
    "deltaE": (r"Candidate-hemisphere $\Delta E$ [GeV]", r"$\Delta E$"),
    "deltaP": (r"Candidate-hemisphere $|\Delta\vec p|$ [GeV]", r"$|\Delta\vec p|$"),
    "lambda_thrust_cos": (r"$\cos\angle(\Lambda,\ \mathrm{thrust})$", r"$\cos(\Lambda,T)$"),
    "gamma_thrust_cos": (r"$\cos\angle(\gamma,\ \mathrm{thrust})$", r"$\cos(\gamma,T)$"),
    "iso_R02_all_energy_over_gamma_E": (r"Photon isolation: $\sum E$ in $\Delta R<0.2$ / $E_\gamma$",
                                        r"iso$_\gamma$ $\sum E/E$"),
    "iso_R02_all_n": (r"Photon isolation: particles in $\Delta R<0.2$", r"iso$_\gamma$ $n$"),
    "lambda0_iso_R02_charged_energy_over_lambda_E": (r"$\Lambda$ isolation: charged $\sum E$ in $\Delta R<0.2$ / $E_\Lambda$",
                                                     r"iso$_\Lambda$ $\sum E/E$"),
    "lambda0_iso_R02_charged_n": (r"$\Lambda$ isolation: charged particles in $\Delta R<0.2$", r"iso$_\Lambda$ $n$"),
}
for q, name in (("B", "b"), ("C", "c"), ("S", "s"), ("Q", "q"), ("G", "g")):
    XLABEL[f"ft_{q}_associated"] = (f"Flavour-tag {name} score, candidate jet", f"FT {name}, cand. jet")
    XLABEL[f"ft_{q}_other"] = (f"Flavour-tag {name} score, max. other jet", f"FT {name}, other jet")
INTEGER = {"iso_R02_all_n", "lambda0_iso_R02_charged_n"}
LOGY = {*(f"ft_{q}_{w}" for q in "BCSQG" for w in ("associated", "other")), "pion_d0sig", "lambda_flight_xyz", "iso_R02_all_energy_over_gamma_E",
        "lambda0_iso_R02_charged_energy_over_lambda_E"}
SUB = "Stage 1 candidates, before BDT; unit-normalised"


def summary():
    return json.loads((MODEL / "training_summary.json").read_text())


# ---------------------------------------------------------------- feature shapes
def feature_histograms(features, bins=50):
    """Edges and weighted histograms per feature, same range rule as the original plots."""
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(DATASET)
    cols = [*features, "label", "weight"]
    rng = np.random.default_rng(20261007)
    samples = {n: [] for n in features}
    # same batch size and seed as the original, so the random subsample is identical
    for batch in pf.iter_batches(batch_size=100_000, columns=features):
        take = rng.random(batch.num_rows) < .025
        for n in features:
            v = batch.column(n).to_numpy(zero_copy_only=False)
            samples[n].append(v[take & np.isfinite(v)])
    edges = {}
    for n in features:
        v = np.concatenate(samples[n])
        lo, hi = np.quantile(v, [.005, .995])
        if n in INTEGER:
            edges[n] = np.arange(np.floor(lo) - .5, np.ceil(hi) + 1.5)
        else:
            edges[n] = np.linspace(lo, hi, bins + 1)
    hist = {lab: {n: np.zeros(len(edges[n]) - 1) for n in features} for lab in (0, 1)}
    for batch in pf.iter_batches(batch_size=500_000, columns=cols):
        y = batch.column("label").to_numpy(zero_copy_only=False)
        w = batch.column("weight").to_numpy(zero_copy_only=False)
        for n in features:
            v = batch.column(n).to_numpy(zero_copy_only=False)
            ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
            for lab in (0, 1):
                m = ok & (y == lab)
                hist[lab][n] += np.histogram(v[m], edges[n], weights=w[m])[0]
    return edges, hist


def binned_auc(sig, bkg):
    fpr = np.r_[0., np.cumsum(bkg[::-1] / bkg.sum())]
    tpr = np.r_[0., np.cumsum(sig[::-1] / sig.sum())]
    a = float(np.trapezoid(tpr, fpr))
    return max(a, 1. - a)


def draw_feature(name, e, sig, bkg, out=None):
    s, b = sig / sig.sum(), bkg / bkg.sum()
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    ax.stairs(b, e, fill=True, color=ts.COLORS["background"], alpha=.30)
    ax.stairs(b, e, color=ts.COLORS["background"], lw=1.6)
    ax.stairs(s, e, color=ts.COLORS["signal"], lw=2.0)
    ax.set_xlabel(XLABEL.get(name, (name,))[0])
    ax.set_ylabel("Fraction of candidates / bin")
    ax.set_xlim(e[0], e[-1])
    log = name in LOGY
    if log:
        ax.set_yscale("log")
        top = max(s.max(), b.max())
        ax.set_ylim(max(min(s[s > 0].min(), b[b > 0].min()) * .5, top * 1e-5), top * 60)
    else:
        ax.set_ylim(0, max(s.max(), b.max()) * 1.8)
    ts.label(ax, SUB)
    handles = [Line2D([], [], color=ts.COLORS["signal"], lw=2, label=ts.LABELS["signal"] + " (truth-matched)"),
               plt.Rectangle((0, 0), 1, 1, facecolor=ts.COLORS["background"], alpha=.3,
                             edgecolor=ts.COLORS["background"], label=ts.LABELS["background"] + " (weighted)")]
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1., .84),
              title=f"single-feature AUC = {binned_auc(sig, bkg):.3f}", title_fontsize=10, fontsize=10)
    ts.save(fig, out or f"feat_{name}.png")


def make_features(names):
    edges, hist = feature_histograms(names)
    for n in names:
        draw_feature(n, edges[n], hist[1][n], hist[0][n])
    return [f"feat_{n}.png" for n in names]


# ---------------------------------------------------------------- correlations
def draw_correlation(kind):
    corr = pd.read_csv(MODEL / f"correlation_{kind}_weighted.csv", index_col=0)
    feats = list(corr.index)
    short = [XLABEL.get(f, (f, f))[1] for f in feats]
    fig, ax = plt.subplots(figsize=(10.5, 9.0))
    im = ax.imshow(corr.to_numpy(), vmin=-1, vmax=1, cmap="RdBu_r")
    ax.set_xticks(range(len(feats)), short, rotation=90, fontsize=10)
    ax.set_yticks(range(len(feats)), short, fontsize=10)
    ax.tick_params(which="minor", length=0)
    ax.tick_params(which="major", length=0, top=False, right=False)
    for i in range(len(feats)):
        for j in range(len(feats)):
            v = corr.iat[i, j]
            if i != j and np.isfinite(v) and abs(v) >= .5:
                ax.text(j, i, f"{v:.1f}".replace("0.", ".").replace("-.", "−."), ha="center", va="center",
                        fontsize=6.5, color="white" if abs(v) > .75 else "black")
    who = (ts.LABELS["signal"] + " (truth-matched)" if kind == "signal"
           else ts.LABELS["background"] + " (physically weighted)")
    ax.set_title(f"{ts.DETECTOR} — {who}", fontsize=12, loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=.046, pad=.02)
    cb.set_label("Weighted Pearson correlation")
    ax.text(1.0, -0.23, r"labels shown for $|\rho|\geq0.5$; 27 BDT input features, Stage 1 candidates",
            transform=ax.transAxes, ha="right", fontsize=9, color="0.3")
    ts.save(fig, f"correlation_{kind}_weighted.png")
    return f"correlation_{kind}_weighted.png"


# ---------------------------------------------------------------- ROC and score
def test_scores():
    """Test partition with BDT score and expected yield, cached after the first validated build."""
    cache = CACHE / "bdt_test_scores.parquet"
    s = summary()
    if cache.exists():
        return pd.read_parquet(cache), s
    import train_v5_weighted_bdt as train
    ts.setup()
    from xgboost import XGBClassifier
    features = s["features"]
    frame = pd.read_parquet(DATASET, columns=[*features, "sample", "label", "weight", "source_file", "event_entry"])
    frame = frame[frame["label"].isin((0, 1)) & np.isfinite(frame["weight"]) & (frame["weight"] > 0)].copy()
    frame = train.add_event_split(frame, s["training_fraction_of_unique_events"], s["seed"])
    key = ["sample", "source_file", "event_entry"]
    events = frame[key + ["split"]].drop_duplicates(key)
    test_fraction = events.assign(t=events.split == "test").groupby("sample").t.mean().to_dict()
    test = frame[frame.split == "test"].copy()
    expect = s["counts_and_yields"]["test"]
    if len(test) != expect["candidates"] or int((test.label == 1).sum()) != expect["signal_candidates"]:
        raise ValueError("Rebuilt test partition differs from training_summary.json")
    model = XGBClassifier()
    model.load_model(MODEL / "v5_weighted_bdt_all27.json")
    test["score"] = model.predict_proba(train.matrix(test, features))[:, 1]
    auc = train.weighted_auc(test, test["score"].to_numpy())
    if abs(auc - s["weighted_auc"]["test"]) > 1e-6:
        raise ValueError(f"Test AUC {auc} differs from summary {s['weighted_auc']['test']}")
    test["expected"] = test["weight"] / test["sample"].map(test_fraction)
    out = test[["sample", "label", "weight", "expected", "score"]].reset_index(drop=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache)
    return out, s


def draw_roc(test, s):
    from sklearn.metrics import roc_auc_score, roc_curve
    sig = test[test.label == 1]
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    curves = [("background", test[test.label == 0], 2.4, "-")] + [
        (k, test[(test.label == 0) & (test["sample"] == k)], 1.6, "--") for k in ("zbb", "zcc", "zss")]
    for key, bkg, lw, ls in curves:
        part = pd.concat([sig, bkg])
        fpr, tpr, _ = roc_curve(part.label, part.score, sample_weight=part.weight)
        a = roc_auc_score(part.label, part.score, sample_weight=part.weight)
        ax.plot(np.clip(fpr, 1e-7, 1), tpr, lw=lw, ls=ls, color="black" if key == "background" else ts.COLORS[key],
                label=f"vs {ts.LABELS[key]}   AUC = {a:.5f}")
    ax.set(xscale="log", xlim=(1e-6, 1), ylim=(0, 1.32), yticks=np.linspace(0, 1, 6), xlabel="Background efficiency (weighted candidates)",
           ylabel="Signal efficiency")
    ax.grid(alpha=.25, which="major")
    ts.label(ax, "BDT test partition (35% of events, never used in training)")
    ax.legend(loc="lower right", fontsize=10)
    ts.save(fig, "roc_test_logx.png")
    return "roc_test_logx.png"


def draw_score(test, s):
    edges = np.geomspace(1e-6, 1., 37)
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    comps = {}
    for k in ("zss", "zcc", "zbb"):
        part = test[test["sample"] == k]
        comps[k] = np.histogram(np.clip(1. - part.score.to_numpy(), 1e-6, 1.), edges, weights=part.expected)[0]
    ts.stack(ax, edges, comps, order=("zss", "zcc", "zbb"),
             labels={k: ts.LABELS[k] + " (non-matched)" for k in comps})
    part = test[test["sample"] == "signal"]
    hs = np.histogram(np.clip(1. - part.score.to_numpy(), 1e-6, 1.), edges, weights=part.expected)[0]
    ax.stairs(hs, edges, color=ts.COLORS["signal"], lw=2.4, label=ts.LABELS["signal"] + " (truth-matched)")
    ax.axvline(1. - FINAL_CUT, color="black", ls="--", lw=1.3, label=f"chosen cut: score > {FINAL_CUT}")
    ax.set(xscale="log", yscale="log", xlim=(1., 1e-6), ylim=(1e2, None), xlabel="1 − BDT score",
           ylabel=r"Expected candidates / bin ($N_Z=6\times10^{12}$)")
    ts.headroom(ax, 1.25, log=True)
    ts.label(ax, "Stage 1 candidates, test partition scaled to full sample")
    ax.legend(loc="upper right", bbox_to_anchor=(1., .84), fontsize=10)
    ts.save(fig, "score_test_expected.png")
    return "score_test_expected.png"


def make_performance():
    test, s = test_scores()
    ts.setup()  # train_v5_weighted_bdt switches to its own style on import
    return [draw_roc(test, s), draw_score(test, s)]


# ---------------------------------------------------------------- gallery (backup)
FLAVOURS = ("zbb", "zcc", "zss")


def gallery_histograms(features, bins=50):
    """As feature_histograms, also split per background sample (same edges rule and subsample)."""
    import pyarrow.parquet as pq
    cache = CACHE / "gallery_feature_hists.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        return z["edges"].item(), z["hist"].item()
    pf = pq.ParquetFile(DATASET)
    rng = np.random.default_rng(20261007)
    samples = {n: [] for n in features}
    for batch in pf.iter_batches(batch_size=100_000, columns=features):
        take = rng.random(batch.num_rows) < .025
        for n in features:
            v = batch.column(n).to_numpy(zero_copy_only=False)
            samples[n].append(v[take & np.isfinite(v)])
    edges = {}
    for n in features:
        v = np.concatenate(samples[n])
        lo, hi = np.quantile(v, [.005, .995])
        edges[n] = (np.arange(np.floor(lo) - .5, np.ceil(hi) + 1.5) if n in INTEGER else np.linspace(lo, hi, bins + 1))
    keys = ("signal", "background", *FLAVOURS)
    hist = {k: {n: np.zeros(len(edges[n]) - 1) for n in features} for k in keys}
    for batch in pf.iter_batches(batch_size=500_000, columns=[*features, "label", "weight", "sample"]):
        y = batch.column("label").to_numpy(zero_copy_only=False)
        w = batch.column("weight").to_numpy(zero_copy_only=False)
        smp = np.asarray(batch.column("sample").to_pylist())
        masks = {"signal": y == 1, "background": y == 0, **{f: (y == 0) & (smp == f) for f in FLAVOURS}}
        for n in features:
            v = batch.column(n).to_numpy(zero_copy_only=False)
            ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
            for k, m in masks.items():
                hist[k][n] += np.histogram(v[ok & m], edges[n], weights=w[ok & m])[0]
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(cache, edges=np.array(edges, dtype=object), hist=np.array(hist, dtype=object))
    return edges, hist


def draw_feature_flavours(name, e, hist):
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    tops, mins = [], []
    for k in FLAVOURS:
        b = hist[k][name] / hist[k][name].sum()
        ax.stairs(b, e, color=ts.COLORS[k], lw=1.7, label=ts.LABELS[k] + f"  (AUC {binned_auc(hist['signal'][name], hist[k][name]):.3f})")
        tops.append(b.max()); mins.append(b[b > 0].min())
    sg = hist["signal"][name] / hist["signal"][name].sum()
    ax.stairs(sg, e, color=ts.COLORS["signal"], lw=2.2, label=ts.LABELS["signal"] + " (truth-matched)")
    tops.append(sg.max()); mins.append(sg[sg > 0].min())
    ax.set_xlabel(XLABEL.get(name, (name,))[0]); ax.set_ylabel("Fraction of candidates / bin"); ax.set_xlim(e[0], e[-1])
    if name in LOGY:
        ax.set_yscale("log"); ax.set_ylim(max(min(mins) * .5, max(tops) * 1e-5), max(tops) * 80)
    else:
        ax.set_ylim(0, max(tops) * 1.9)
    ts.label(ax, "Stage 1 candidates, before BDT; each sample unit-normalised")
    ax.legend(loc="upper right", bbox_to_anchor=(1., .84), fontsize=9.5)
    ts.save(fig, f"gal_featflav_{name}.png")


def draw_importance():
    imp = pd.read_csv(MODEL / "feature_importance.csv").sort_values("gain_importance")
    fig, ax = plt.subplots(figsize=(7.6, 8.4))
    ft = imp.feature.str.startswith("ft_")
    iso = imp.feature.str.contains("iso")
    col = np.where(ft, ts.COLORS["zcc"], np.where(iso, ts.COLORS["zss"], ts.COLORS["background"]))
    ax.barh(range(len(imp)), imp.gain_importance, color=col)
    ax.set_yticks(range(len(imp)), [XLABEL.get(f, (f, f))[1] for f in imp.feature], fontsize=10)
    ax.tick_params(axis="y", which="both", length=0)
    ax.set_xlabel("XGBoost gain importance (normalised to 1)")
    ax.set_xlim(0, imp.gain_importance.max() * 1.25)
    for i, v in enumerate(imp.gain_importance):
        ax.text(v + .004, i, f"{v:.3f}", va="center", fontsize=8.5)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, label=l) for c, l in
               ((ts.COLORS["background"], "kinematics / vertexing"), (ts.COLORS["zss"], "isolation"), (ts.COLORS["zcc"], "flavour tagging"))]
    ax.legend(handles=handles, loc="lower right", fontsize=10)
    ax.set_title(f"{ts.DETECTOR} — v5 BDT, 27 inputs", fontsize=12, loc="left")
    ts.save(fig, "gal_bdt_importance.png")


def all_scores():
    """Every training-dataset candidate with its split and frozen-model score (cached, test AUC checked)."""
    cache = CACHE / "bdt_all_scores.parquet"
    s = summary()
    if cache.exists():
        return pd.read_parquet(cache), s
    import train_v5_weighted_bdt as train
    from xgboost import XGBClassifier
    features = s["features"]
    frame = pd.read_parquet(DATASET, columns=[*features, "sample", "label", "weight", "source_file", "event_entry"])
    frame = frame[frame["label"].isin((0, 1)) & np.isfinite(frame["weight"]) & (frame["weight"] > 0)].copy()
    frame = train.add_event_split(frame, s["training_fraction_of_unique_events"], s["seed"])
    model = XGBClassifier(); model.load_model(MODEL / "v5_weighted_bdt_all27.json")
    frame["score"] = model.predict_proba(train.matrix(frame, features))[:, 1]
    for part in ("train", "validation", "test"):
        auc = train.weighted_auc(frame[frame.split == part], frame.loc[frame.split == part, "score"].to_numpy())
        if abs(auc - s["weighted_auc"][part]) > 1e-6:
            raise ValueError(f"{part} AUC {auc} differs from summary {s['weighted_auc'][part]}")
    out = frame[["sample", "label", "weight", "split", "score"]].reset_index(drop=True)
    CACHE.mkdir(parents=True, exist_ok=True); out.to_parquet(cache)
    return out, s


def draw_overtraining(sc, s):
    edges = np.geomspace(1e-6, 1., 41)
    x = lambda f: np.clip(1. - f.score.to_numpy(), 1e-6, 1.)  # noqa: E731
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    for lab, key in ((1, "signal"), (0, "background")):
        for part, style in (("train", "fill"), ("test", "points")):
            f = sc[(sc.label == lab) & (sc.split == part)]
            h, _ = np.histogram(x(f), edges, weights=f.weight); h2, _ = np.histogram(x(f), edges, weights=f.weight ** 2)
            n = h.sum(); h, err = h / n, np.sqrt(h2) / n
            if style == "fill":
                ax.stairs(h, edges, fill=True, alpha=.3, color=ts.COLORS[key], label=f"{ts.LABELS[key]}, training (30%)")
            else:
                ok = h > 0
                ax.errorbar(np.sqrt(edges[1:] * edges[:-1])[ok], h[ok], yerr=err[ok], fmt="o", ms=3.5, color=ts.COLORS[key],
                            label=f"{ts.LABELS[key]}, test (35%)")
    ax.axvline(1. - FINAL_CUT, color="black", ls="--", lw=1.2, ymax=.78, label=f"score > {FINAL_CUT}")
    a = s["weighted_auc"]
    ax.set(xscale="log", yscale="log", xlim=(1., 1e-6), xlabel="1 − BDT score", ylabel="Fraction of weighted candidates / bin")
    ts.headroom(ax, 1.6, log=True)
    ts.label(ax, f"AUC train {a['train']:.5f}, validation {a['validation']:.5f}, test {a['test']:.5f}")
    ax.legend(loc="upper right", bbox_to_anchor=(1., .84), fontsize=9.5)
    ts.save(fig, "gal_bdt_overtraining.png")


def draw_efficiency_vs_cut(sc):
    test = sc[sc.split == "test"]
    cuts = 1. - np.geomspace(1e-6, 1., 300)
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    groups = [("signal", test.label == 1, 2.4, "-")] + [(k, (test.label == 0) & (test["sample"] == k), 1.7, "--") for k in FLAVOURS]
    for key, m, lw, ls in groups:
        f = test[m]; order = np.argsort(f.score.to_numpy())
        sc_sorted = f.score.to_numpy()[order]; w = f.weight.to_numpy()[order]
        cum = np.cumsum(w[::-1])[::-1] / w.sum()  # efficiency of score >= sc_sorted
        eff = np.interp(cuts, sc_sorted, cum, left=1., right=0.)
        ax.plot(1. - cuts, np.clip(eff, 1e-9, 1), lw=lw, ls=ls, color=ts.COLORS[key],
                label=ts.LABELS[key] + (" (truth-matched)" if key == "signal" else ""))
    ax.axvline(1. - FINAL_CUT, color="black", ls=":", lw=1.2, ymax=.78, label=f"score > {FINAL_CUT}")
    ax.set(xscale="log", yscale="log", xlim=(1., 1e-6), ylim=(1e-7, 30), xlabel="1 − (BDT score cut)",
           ylabel="Candidate efficiency (weighted)")
    ts.label(ax, "test partition, Stage 1 candidates; efficiency of score > cut")
    ax.legend(loc="lower left", fontsize=10)
    ts.save(fig, "gal_bdt_efficiency_vs_cut.png")


def draw_score_flavours(sc):
    test = sc[sc.split == "test"]
    edges = np.geomspace(1e-6, 1., 41)
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    for key, m, lw in [("signal", test.label == 1, 2.4)] + [(k, (test.label == 0) & (test["sample"] == k), 1.7) for k in FLAVOURS]:
        f = test[m]
        h = np.histogram(np.clip(1. - f.score.to_numpy(), 1e-6, 1.), edges, weights=f.weight)[0]
        ax.stairs(h / h.sum(), edges, color=ts.COLORS[key], lw=lw, label=ts.LABELS[key] + (" (truth-matched)" if key == "signal" else ""))
    ax.axvline(1. - FINAL_CUT, color="black", ls="--", lw=1.2, ymax=.78, label=f"score > {FINAL_CUT}")
    ax.set(xscale="log", yscale="log", xlim=(1., 1e-6), xlabel="1 − BDT score", ylabel="Fraction of weighted candidates / bin")
    ts.headroom(ax, 1.6, log=True)
    ts.label(ax, "test partition, each sample unit-normalised")
    ax.legend(loc="upper right", bbox_to_anchor=(1., .84), fontsize=10)
    ts.save(fig, "gal_bdt_score_per_flavour.png")


def make_gallery():
    s = summary(); feats = s["features"]
    edges, hist = gallery_histograms(feats)
    manifest = []
    for n in feats:
        draw_feature(n, edges[n], hist["signal"][n], hist["background"][n], out=f"gal_feat_{n}.png")
        draw_feature_flavours(n, edges[n], hist)
    draw_importance()
    manifest.append({"file": "gal_bdt_importance.png", "title": "BDT feature importance",
                     "caption": "XGBoost gain importance of the 27 inputs of the frozen v5 model (model_complete/feature_importance.csv), grouped by type."})
    sc, s = all_scores()
    ts.setup()  # train_v5_weighted_bdt switches to its own style on import
    draw_overtraining(sc, s); draw_efficiency_vs_cut(sc); draw_score_flavours(sc)
    manifest += [
        {"file": "gal_bdt_overtraining.png", "title": "BDT overtraining check",
         "caption": "Frozen-model score of truth-matched signal and weighted Zbb+Zcc+Zss for the training (30%) and test (35%) event partitions, each class unit-normalised."},
        {"file": "gal_bdt_score_per_flavour.png", "title": "BDT score per background flavour",
         "caption": "Test-partition score of signal, Zbb, Zcc and Zss Stage 1 candidates, physically weighted and unit-normalised per sample."},
        {"file": "gal_bdt_efficiency_vs_cut.png", "title": "Candidate efficiency vs. BDT cut",
         "caption": "Weighted candidate efficiency of score > cut on the test partition for signal and each background flavour; the chosen cut is marked."}]
    for n in feats:
        lab = XLABEL.get(n, (n,))[0]
        manifest.append({"file": f"gal_feat_{n}.png", "title": f"BDT input: {lab}",
                         "caption": "Stage 1 candidates before the BDT: truth-matched signal vs physically weighted Zbb+Zcc+Zss, unit-normalised."})
        manifest.append({"file": f"gal_featflav_{n}.png", "title": f"BDT input per flavour: {lab}",
                         "caption": "Stage 1 candidates before the BDT: signal, Zbb, Zcc and Zss separately, each physically weighted and unit-normalised."})
    (ts.FIGDIR / "gallery_bdt.json").write_text(json.dumps(manifest, indent=1) + "\n")
    return [m["file"] for m in manifest]


TASKS = {"features": lambda: make_features(FEATURES_SHOWN),
         "correlation_signal": lambda: [draw_correlation("signal")],
         "correlation_background": lambda: [draw_correlation("background_mixture")],
         "performance": make_performance}


def run(name):
    return TASKS[name]()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gallery", action="store_true", help="only the backup gallery figures (gal_*.png, gallery_bdt.json)")
    ap.add_argument("--only", nargs="*", choices=[*TASKS, *[f"feat_{n}" for n in FEATURES_SHOWN]],
                    help="task names, or feat_<feature> for single feature plots")
    args = ap.parse_args()
    t0 = time.time()
    if args.gallery:
        out = make_gallery()
        print(f"[gallery] {len(out)} figures in {time.time() - t0:.0f} s -> {ts.FIGDIR}")
        return
    names = args.only or list(TASKS)
    feats = [n[5:] for n in names if n.startswith("feat_")]
    tasks = [n for n in names if n in TASKS]
    if feats:
        print(make_features(feats))
    with ProcessPoolExecutor(len(tasks) or 1) as ex:
        for name, out in zip(tasks, ex.map(run, tasks)):
            print(f"[{name}] {', '.join(out)}", flush=True)
    print(f"done in {time.time() - t0:.0f} s -> {ts.FIGDIR}")


if __name__ == "__main__":
    main()
