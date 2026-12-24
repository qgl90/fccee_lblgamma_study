#!/usr/bin/env python3
"""B -> gamma gamma at Tera-Z with SM branching fractions: expected observation significance, precision and
B0 limit per calorimeter design (v3 design table), with the MEASURED Z->bb and Z->cc/ss/ud backgrounds
(PI requests 2026-12-07 and 2026-12-10).

Components of a binned (20 MeV) Poisson model in m(gamma gamma) = [4.6, 6.0] GeV, per design d and BDT cut c:
  B0 -> gamma gamma   SM 1.35e-8   shape: DSCB fit of truth-matched v3 100k (gg_mass_calo_<d>), eff per generated decay
  Bs -> gamma gamma   SM 2.96e-7   same (Shen, Wang, Wei, JHEP 12 (2020) 169, arXiv:2009.02723, Eq. 159)
  B0 -> pi0 pi0       PDG 1.46e-6 x B(pi0->gg)^2, fixed; shape: KDE of the v3 bd2pi0pi0 candidates (mostly merged pi0)
Z -> bb fakes       inclusive Z->bb Stage 1 (slice test split x4 + soft-cut files), weighted to N_Z B(Z->bb);
                     shape: one weighted exponential per flavour at the actual BDT cut, norm free
Z -> cc/ss/ud fakes  500 central files per flavour (zqq_v5_gg, soft BDT > 0.05 in Stage 1), weighted to
                     N_Z B(Z->cc/ss/ud) with B = 0.1203/0.156/0.272; same exponential-shape treatment as Z->bb.
The fake background mass is the
nominal Delphes m(gamma gamma) for every design: the Zbb fake topology and the pi0-veto rejection were found
design-independent (docs/GG_PI0_VETO_COST_REVIEW_2026-12-06.md); the per-design smearing of a broad spectrum is
neglected. Optional pi0/eta veto scenario (pi0 partner > 0.2 GeV, eta > 1.0 GeV) with the per-design signal and
Zbb kept fractions of docs/data/gg_pi0_veto_designs_angular_20261206.json (measured at BDT > 0.4; factorisation
with the BDT cut assumed). Expected results on the Asimov data set: discovery significance of each signal
(likelihood ratio, others profiled), sigma(N)/N (Fisher), and the 95% CL expected UL on B(B0 -> gamma gamma) when
B0 is absent (1.96 sigma, floor 3 events). Exploratory truth-level ECAL emulation (v3 table); BDT inputs are
Delphes IDEA for every design.

Usage:
  myenv/run python studies/calo_designs/gg_sm_reach.py collect --zqq --out /tmp/rquaglia@cern.ch/gg_sm_reach/cands.parquet --workers 24
  myenv/run python studies/calo_designs/gg_sm_reach.py analyze --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands.parquet \
      --out docs/data/gg_sm_reach_20261212.json --fig studies/calo_designs/figures/gg_sm_reach_20261212.png

The default collector uses the 2026-12-12 all-flavour model and recomputes its
score.  To reproduce the historical 2026-12-10 Zbb-only frozen baseline, pass
``--model /tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg --use-stored-scores``.
"""
import argparse
import glob
import datetime
import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
XRD = "root://eoslhcb.cern.ch/"
MODEL = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_flavour_bdt_20261212/model"
LEGACY_MODEL = "/tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg"   # Zbb-only 2026-12-05 model, retained for history
V3 = [d["name"] for d in json.loads((REPO / "config/calo_designs_v3.json").read_text())["designs"]]
V1MAIN = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
MAIN = ["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
CUTS = [0.4, 0.7, 0.9, 0.95, 0.98, 0.99, 0.995, 0.998, 0.999, 0.9995, 0.9998, 0.9999, 0.99995, 0.99998]
RANGE = (4.6, 6.0)
BF = {"bd2gammagamma": 1.352e-8, "bs2gammagamma": 2.964e-7}
VETO_LABEL = {"idea_delphes": "idea_delphes|tower (closure)", "idea_crystal": "idea_crystal|upstream IDEA card", "cld": "cld|a2",
              "allegro": "allegro|a2", "grainita": "grainita|ALFA card", "best": "best|a0.8", "nominal": "idea_delphes|tower (closure)"}


# Weight of a zbb_slice candidate relative to a zbb_soft one. Only the test quarter of the slice is kept, and the
# exposure counts that quarter (0.25 x slice), so the weights are equal. Results frozen before 2026-12-23 used 4 on top
# of that, which double counts: their Z->bb yields are 8-10% too high. Those files do not record the factor.
SLICE_WEIGHT = 1.0
FROZEN_SLICE_WEIGHT = 4.0


def slice_weight_of(reach):
    """Factor used by a reach JSON, so follow-up studies stay consistent with the file they start from."""
    return float(reach["inputs"].get("zbb_slice_weight_factor", FROZEN_SLICE_WEIGHT))


def staged(study):
    out = []
    for f in sorted(glob.glob(str(REPO / f"work/condor_tasks/{study}/stage1/status/*.json"))):
        s = json.load(open(f))
        if s.get("state") == "done":
            out.append((Path(f).stem.rsplit("_chunk", 1)[0], s["staged"][0]))
    return out


def job(arg):
    import awkward as ak
    import uproot
    import xgboost as xgb
    sys.path.insert(0, str(REPO / "studies/mva"))
    import train_mode_bdt as tm
    model_dir, recompute, kind, sample, path = arg
    f = uproot.open(XRD + path)
    evp = int(f["eventsProcessed"].member("fVal"))
    t = f["events"]
    if t.num_entries == 0:
        return pd.DataFrame(), {"kind": kind, "sample": sample, "events": evp}
    feats = json.loads((Path(model_dir) / "training_summary.json").read_text())["features"]
    designs = V3 if kind == "signal" else V1MAIN
    cols = ["gg_mass", "event_entry"] + [f"gg_mass_calo_{d}" for d in designs] + (["gg_truth_matched"] if kind == "signal" else [])
    stored = kind in ("zbb_soft", "zqq") and not recompute
    a = t.arrays(list(dict.fromkeys(cols + (["gg_bdt_score"] if stored else feats))))
    n = ak.to_numpy(ak.num(a.gg_mass))
    if stored:
        score = ak.to_numpy(ak.flatten(a.gg_bdt_score))
    else:
        bst = xgb.Booster(); bst.load_model(str(Path(model_dir) / "model.json"))
        X = np.column_stack([ak.to_numpy(ak.flatten(a[c])).astype(np.float32) for c in feats]); X[~np.isfinite(X)] = -999.0
        score = bst.predict(xgb.DMatrix(X))
    ev = np.repeat(np.arange(len(n)), n)
    d = {"score": score, "event": ev, "mass_nominal": ak.to_numpy(ak.flatten(a.gg_mass))}
    for de in designs:
        d[f"mass_{de}"] = ak.to_numpy(ak.flatten(a[f"gg_mass_calo_{de}"]))
    if kind == "signal":
        d["truth"] = ak.to_numpy(ak.flatten(a.gg_truth_matched)).astype(np.int8)
    df = pd.DataFrame(d)
    if kind == "zqq":   # the all-flavour model trains on half of these events (split code 0)
        code = tm.split_code([sample] * len(n), [Path(path).name] * len(n), ak.to_numpy(a.event_entry))
        df["trained"] = (code == 0)[df.event.to_numpy()]
    if kind == "zbb_slice":
        test = tm.split_code(["zbb"] * len(n), [Path(path).name] * len(n), ak.to_numpy(a.event_entry)) == 2
        df = df[test[df.event.to_numpy()]]
    keep = (df.score > 0.05) & (df.filter(like="mass_").max(axis=1) > RANGE[0] - 0.2) & (df.filter(like="mass_").min(axis=1) < RANGE[1] + 0.2)
    if kind == "signal":
        keep |= False
    df = df[keep].copy()
    df["kind"], df["sample"], df["file"] = kind, sample, Path(path).name
    return df, {"kind": kind, "sample": sample, "events": evp}


def collect(a):
    model_dir = Path(a.model or MODEL)
    raw = [("signal", s, p) for s, p in staged("sig_v5_calo_v3_gg")]
    raw += [("zbb_slice", "zbb", p) for _, p in staged("zbb_v5_mva_gg")]
    raw += [("zbb_soft", "zbb", p) for _, p in staged("zbb_v5_bdt_gg")]
    if a.zqq:
        raw += [("zqq", s, p) for s, p in staged("zqq_v5_gg")]
    jobs = [(model_dir, a.recompute_scores, *x) for x in raw]
    if a.max_files:
        jobs = jobs[:a.max_files] + [j for j in jobs if j[2] == "zbb_soft"][:a.max_files]
    print(f"{len(jobs)} files", flush=True)
    dfs, ev = [], {}
    with ProcessPoolExecutor(a.workers) as ex:
        for i, (df, info) in enumerate(ex.map(job, jobs, chunksize=4)):
            if len(df):
                dfs.append(df)
            k = (info["kind"], info["sample"]); ev[k] = ev.get(k, 0) + info["events"]
            if i % 500 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
    out = pd.concat(dfs, ignore_index=True)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(a.out)
    meta = {"events": {f"{k[0]}|{k[1]}": v for k, v in ev.items()}, "files": len(jobs),
            "model": str(model_dir), "recompute_scores": bool(a.recompute_scores)}
    Path(a.out + ".meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    print("wrote", a.out, out.groupby(["kind", "sample"]).size().to_dict(), meta["events"])


def _trained_events(arg):
    """Rows of one Z->cc/ss/ud file that the all-flavour model was trained on."""
    import uproot
    sys.path.insert(0, str(REPO / "studies/mva"))
    import train_mode_bdt as tm
    sample, path = arg
    entry = uproot.open(XRD + path)["events"]["event_entry"].array(library="np")
    code = tm.split_code([sample] * len(entry), [Path(path).name] * len(entry), entry)
    return sample, Path(path).name, np.flatnonzero(code == 0)


def light_trained_flag(z, workers=16):
    """Training flag for candidate tables collected before 2026-12-24, which do not store it."""
    paths = [(s, p) for s, p in staged("zqq_v5_gg")]
    light = z.kind == "zqq"
    have = set(map(tuple, z.loc[light, ["sample", "file"]].drop_duplicates().to_numpy()))
    flag = np.zeros(len(z), bool)
    groups = z[light].groupby(["sample", "file"]).indices
    where = np.flatnonzero(light.to_numpy())
    events = z.event.to_numpy()
    with ProcessPoolExecutor(workers) as ex:
        for s, name, rows in ex.map(_trained_events, [x for x in paths if (x[0], Path(x[1]).name) in have], chunksize=8):
            pos = where[groups[(s, name)]]
            flag[pos] = np.isin(events[pos], rows)
            have.discard((s, name))
    if have:
        raise SystemExit(f"no Stage 1 file for {len(have)} light-flavour tables, e.g. {sorted(have)[:2]}")
    return flag


# ---------------------------------------------------------------- analysis
def expo_template(m, w, edges):
    """Weighted unbinned exponential fit exp(-k m) in RANGE; returns bin probabilities and k."""
    from scipy.optimize import minimize_scalar
    lo, hi = edges[0], edges[-1]
    s = (m > lo) & (m < hi); m, w = m[s], w[s]
    def nll(k):
        norm = (math.exp(-k * lo) - math.exp(-k * hi)) / k if abs(k) > 1e-9 else hi - lo
        return -np.sum(w * (-k * m - math.log(norm)))
    k = minimize_scalar(nll, bounds=(-5, 20), method="bounded").x
    cdf = lambda x: (math.exp(-k * lo) - np.exp(-k * x)) / (math.exp(-k * lo) - math.exp(-k * hi))  # noqa: E731
    return np.diff(cdf(edges)), float(k)


def nll_model(theta, comps, n_obs):
    mu = sum(t * c for t, c in zip(theta, comps))
    mu = np.maximum(mu, 1e-12)
    return float(np.sum(mu - n_obs * np.log(mu)))


def fit(n_obs, comps, fixed, free_mask, x0):
    """Poisson profile fit, parameters scaled to their expected magnitudes."""
    from scipy.optimize import minimize
    x0 = np.asarray(x0, float)
    idx = np.array([i for i, f in enumerate(free_mask) if f], int)
    scale = np.maximum(np.abs(x0[idx]), 1.0)
    base = nll_model(n_obs, comps, n_obs)
    norm = max(float(np.sum(n_obs)), 1.0)
    def f(p):
        th = x0.copy(); th[idx] = p * scale
        if np.any(th[idx] < 0):
            return 1e30
        return 2.0 * (nll_model(th, comps, n_obs) - base) / norm
    r = minimize(f, x0[idx] / scale, method="Nelder-Mead",
                 options={"maxiter": 5000, "xatol": 1e-9, "fatol": 1e-11})
    th = x0.copy(); th[idx] = r.x * scale
    return th, nll_model(th, comps, n_obs), bool(r.success)


def dscb_template(m, edges):
    """Binned extended-likelihood DSCB (5 MeV bins, 1 MeV integration grid).

    Same shape and bin-probability contract as limit_reach.dscb_template; the local
    binned likelihood keeps the BDT/design scan tractable.
    """
    from scipy.optimize import minimize
    import limit_reach as lr
    lo, hi = edges[0], edges[-1]
    m = m[(m > lo) & (m < hi)]
    grid = np.arange(lo, hi + 0.0005, 0.001)
    be = np.arange(lo, hi + 0.0025, 0.005)
    h, _ = np.histogram(m, bins=be)
    ctr = 0.5 * (be[1:] + be[:-1])
    med = np.median(m); w = np.subtract(*np.percentile(m, [75, 25])) / 1.35
    def nll(p):
        mu, ls, la, lnl, ra, lnr = p
        par = (mu, np.exp(ls), np.exp(la), 1. + np.exp(lnl), np.exp(ra), 1. + np.exp(lnr))
        pdf = lr.dscb_pdf(grid, *par)
        v = lr.dscb_pdf(ctr, *par) / np.trapezoid(pdf, grid) * (grid[1] - grid[0])
        return -np.sum(h * np.log(np.maximum(v, 1e-300)))
    x0 = [med, np.log(w), np.log(1.5), np.log(2.), np.log(1.5), np.log(2.)]
    r = minimize(nll, x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-5, "fatol": 1e-4})
    mu, ls, la, lnl, ra, lnr = r.x
    par = (mu, np.exp(ls), np.exp(la), 1. + np.exp(lnl), np.exp(ra), 1. + np.exp(lnr))
    cdf = np.concatenate([[0.], np.cumsum(0.5 * (lr.dscb_pdf(grid[1:], *par) + lr.dscb_pdf(grid[:-1], *par)) * np.diff(grid))])
    cdf /= cdf[-1]
    return np.diff(np.interp(edges, grid, cdf)), {
        "mu": par[0], "sigma": par[1], "alpha_l": par[2], "n_l": par[3],
        "alpha_r": par[4], "n_r": par[5], "n_fit": int(len(m)), "converged": bool(r.success),
        "method": "binned_5mev_extended_likelihood"}



def asimov(comps, yields):
    """comps: unit-normalised templates [B0, Bs, bkg, peak]; yields: their expected counts (peak fixed)."""
    n_a = sum(y * c for y, c in zip(yields, comps))
    out = {}
    # Fisher on the free parameters (B0, Bs, bkg)
    J = np.vstack(comps[:3]); I = (J / np.maximum(n_a, 1e-12)) @ J.T
    cov = np.linalg.inv(I)
    out["sigma_N"] = {"B0": float(np.sqrt(cov[0, 0])), "Bs": float(np.sqrt(cov[1, 1])), "bkg": float(np.sqrt(cov[2, 2]))}
    y0, y1 = float(yields[0]), float(yields[1])
    if y0 > 0 and y1 > 0:
        var_log = cov[0, 0] / y0 ** 2 + cov[1, 1] / y1 ** 2 - 2.0 * cov[0, 1] / (y0 * y1)
        out["sigma_log_ratio"] = float(math.sqrt(max(var_log, 0.0)))
        out["r_lambda_stat"] = float(0.5 * out["sigma_log_ratio"])
    else:
        out["sigma_log_ratio"] = None
        out["r_lambda_stat"] = None
    nll_a = nll_model(np.array(yields, float), comps, n_a)
    out["profile_converged"] = {}
    for i, name in ((0, "B0"), (1, "Bs")):
        x0 = list(yields); x0[i] = 0.0
        free = [True, True, True, False]; free[i] = False
        _, nll0, ok = fit(n_a, comps, None, free, x0)
        out["profile_converged"][name] = ok
        out[f"Z_{name}"] = float(math.sqrt(max(2 * (nll0 - nll_a), 0)))
    # UL on B0 if absent: Asimov with B0 = 0
    y0 = list(yields); y0[0] = 0.0
    n0 = sum(y * c for y, c in zip(y0, comps))
    I0 = (J / np.maximum(n0, 1e-12)) @ J.T
    out["ul_events_B0"] = float(max(1.96 * math.sqrt(np.linalg.inv(I0)[0, 0]), 3.0))
    return out


def analyze(a):
    sys.path.insert(0, str(HERE))
    import limit_reach as lr
    df = pd.read_parquet(a.cands)
    meta = json.loads(Path(a.cands + ".meta.json").read_text())
    ref = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    nz = ref["N_Z"]
    n_b0 = nz * ref["B_Zbb"] * ref["two_b_hadrons"] * ref["f_d"]["value"]
    n_bs = nz * ref["B_Zbb"] * ref["two_b_hadrons"] * ref["f_s"]["value"]
    bpi = ref["modes"]["B0_pi0pi0"]["value"] * ref["B_pi0_gg"]["value"] ** 2
    ev = meta["events"]
    gen = {s: ev[f"signal|{s}"] for s in ("bd2gammagamma", "bs2gammagamma", "bd2pi0pi0")}
    n_eff_zbb = ev["zbb_soft|zbb"] + 0.25 * ev["zbb_slice|zbb"]
    w_soft = nz * ref["B_Zbb"] / n_eff_zbb
    bf_zqq = {"zcc": ref["B_Zcc"], "zss": ref["B_Zss"], "zud": ref["B_Zud"]}
    heldout = 1.0 if a.zqq_split == "all" else 0.5   # events left when the training half is dropped
    w_zqq = {s: nz * bf_zqq[s] / (heldout * ev[f"zqq|{s}"]) for s in bf_zqq if ev.get(f"zqq|{s}")}
    veto = json.loads((REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json").read_text())["configs"]
    edges = np.arange(RANGE[0], RANGE[1] + 1e-9, 0.02)
    sig = df[df.kind == "signal"]; z = df[df.kind != "signal"].copy()
    if a.zqq_split == "heldout":
        trained = z.trained.eq(True).to_numpy() if "trained" in z else light_trained_flag(z, a.workers)
        z = z[~trained].copy()
    z["w"] = a.slice_weight * w_soft
    z.loc[z.kind == "zbb_soft", "w"] = w_soft
    for s, w in w_zqq.items():
        z.loc[(z.kind == "zqq") & (z["sample"] == s), "w"] = w
    res = {"inputs": {"cands": a.cands, "meta": meta, "n_B0": n_b0, "n_Bs": n_bs, "bf": BF, "B0_pi0pi0_x_Bpi0gg2": bpi,
                      "zbb_effective_events": n_eff_zbb, "zbb_weight_per_candidate": w_soft,
                      "zbb_slice_weight_factor": a.slice_weight,
                      "zqq_effective_events": {fl: heldout * ev.get(f"zqq|{fl}", 0) for fl in ("zcc", "zss", "zud")},
                      "zqq_weight_per_candidate": w_zqq,
                      "zqq_branching_fractions": {"zcc": ref["B_Zcc"], "zss": ref["B_Zss"], "zud": ref["B_Zud"]},
                      "zqq_split": a.zqq_split,
                      "z_flavour_training_events_fraction": 0.5 if a.zqq_split == "all" else 0.0,
                      "veto_scenario": "pi0_0p2_eta_1p0 (signal and Zbb measured; Zcc/Zss/Zud = Zbb by factorisation)"},
           "designs": {}, "notes": __doc__.split("Usage")[0],
           "status": "frozen", "frozen_date": a.date,
           "selection": {
               "name": "all_flavour_precision_reference_20261212",
               "model": "gg_flavour_bdt_20261212",
               "model_dir": meta.get("model"),
               "backgrounds": "Zbb + Zcc + Zss + Zud, measured inclusive candidates, all four flavours in the BDT training",
               "working_point": "per design: minimum sigma(ln(Bs/B0)) among cuts with Z(B0) >= 5; otherwise maximum Z(B0)",
               "veto": "pi0_0p2_eta_1p0 (signal and Zbb measured; Zcc/Zss/Zud = Zbb by factorisation)",
               "status_note": "Full-information reference selection; the 2026-12-10 Zbb-only result is retained as frozen history."
           }}
    zcache = {}
    def z_background(c):
        if c in zcache:
            return zcache[c]
        zz = z[z.score > c]
        zin = zz[(zz.mass_nominal > RANGE[0]) & (zz.mass_nominal < RANGE[1])]
        n_raw = int(len(zin)); n_bkg = float(zin.w.sum())
        # shape and composition at the actual cut: one normalized exponential per flavour
        zl = zz[(zz.mass_nominal > RANGE[0]) & (zz.mass_nominal < RANGE[1])]
        bt = np.zeros(len(edges) - 1); slope = {}; raw_fl = {}; exp_fl = {}
        for fl in ("zbb", "zcc", "zss", "zud"):
            f = zl[zl["sample"] == fl]
            if not len(f):
                continue
            t, slope[fl] = expo_template(f.mass_nominal.to_numpy(), f.w.to_numpy(), edges)
            bt += t * f.w.sum()
            raw_fl[fl] = int(len(f)); exp_fl[fl] = float(f.w.sum())
        if bt.sum() > 0:
            bt /= bt.sum()
        if n_raw < 3:
            # 90% CL upper bound on zero raw candidates, weighted by the largest per-candidate weight
            n_bkg = 2.3 * max([w_soft] + list(w_zqq.values()))
        zcache[c] = (bt, n_bkg, {"raw": n_raw, "expected": n_bkg, "slope": slope,
                                "raw_by_flavour": raw_fl, "expected_by_flavour": exp_fl,
                                "mc_limited": n_raw < 3})
        return zcache[c]
    sig_cache = {}
    def signal_shape(s, c):
        key = (s, c)
        if key not in sig_cache:
            sig_cache[key] = sig[(sig["sample"] == s) & (sig.truth == 1) & (sig.score > c)]
        return sig_cache[key]
    selected = a.designs or (MAIN + [x for x in V3 if x not in MAIN])
    for d in selected:
        if d not in MAIN + V3:
            raise SystemExit(f"unknown design {d}")
        mcol = "mass_nominal" if d == "nominal" else f"mass_{d}"
        if mcol not in sig.columns:
            continue
        r = {}
        for c in CUTS:
            row = {}
            comps, yields, info = [], [], {}
            for s in ("bd2gammagamma", "bs2gammagamma"):
                g = sig[(sig["sample"] == s) & (sig.truth == 1) & (sig.score > c)]
                inr = g[(g[mcol] > RANGE[0]) & (g[mcol] < RANGE[1])]
                eff = inr.groupby(["file", "event"]).ngroups / gen[s]
                tpl, shape = dscb_template(inr[mcol].to_numpy(), edges)
                comps.append(tpl); yields.append((n_b0 if s.startswith("bd") else n_bs) * BF[s] * eff)
                info[s] = {"eff": eff, "sigma_mev": 1000 * shape["sigma"], "mu_gev": shape["mu"], "n_fit": shape["n_fit"]}
            bt, n_bkg, zinfo = z_background(c)
            comps.append(bt); yields.append(n_bkg)
            p = sig[(sig["sample"] == "bd2pi0pi0") & (sig.score > c)]
            pin = p[(p[mcol] > RANGE[0]) & (p[mcol] < RANGE[1])]
            n_pk = n_b0 * bpi * pin.groupby(["file", "event"]).ngroups / gen["bd2pi0pi0"]
            comps.append(lr.smooth_template(pin[mcol].to_numpy(), edges) if len(pin) else np.zeros(len(edges) - 1))
            yields.append(n_pk)
            info["zbb"] = zinfo
            info["pi0pi0"] = {"raw": int(len(pin)), "expected": n_pk}
            for scen in ("none", "pi0_0p2_eta_1p0"):
                y = list(yields)
                if scen != "none":
                    vc = next(x for x in veto[VETO_LABEL[d if d in VETO_LABEL else d.split("_ang")[0]]]["combined"]
                              if x["pi0_t"] == 0.2 and x["eta_t"] == 1.0)
                    y[0] *= vc["signal_kept"]["bd2gammagamma"]; y[1] *= vc["signal_kept"]["bs2gammagamma"]; y[2] *= vc["zbb_kept"]
                o = asimov(comps, y)
                o["yields"] = {"B0": y[0], "Bs": y[1], "zbb": y[2], "pi0pi0": y[3]}
                o["ul_bf_B0"] = o["ul_events_B0"] / max(y[0] / BF["bd2gammagamma"], 1e-30)
                o["rel_prec"] = {"B0": o["sigma_N"]["B0"] / max(y[0], 1e-30), "Bs": o["sigma_N"]["Bs"] / max(y[1], 1e-30)}
                row[scen] = o
            row["info"] = info
            r[str(c)] = row
        zc = {c: r[str(c)]["pi0_0p2_eta_1p0"] for c in CUTS}
        best_sig = max(CUTS, key=lambda c: zc[c]["Z_B0"])
        measurable = [c for c in CUTS if zc[c]["Z_B0"] >= 5.0 and zc[c].get("sigma_log_ratio") is not None]
        if measurable:
            best_ratio = min(measurable, key=lambda c: zc[c]["sigma_log_ratio"])
            best_b0 = min(measurable, key=lambda c: zc[c]["rel_prec"]["B0"])
            reference, regime = best_ratio, "precision"
        else:
            best_ratio = best_b0 = None
            reference, regime = best_sig, "limit"
        res["designs"][d] = {
            "cuts": r, "best_cut_B0": best_sig,
            "best_cut_ratio_precision": best_ratio, "best_cut_B0_precision": best_b0,
            "reference_cut": reference, "reference_regime": regime,
            "reference_scenario": "pi0_0p2_eta_1p0",
        }
        b = r[str(reference)]
        print(f"{d:16s} reference cut {reference} ({regime}); significance cut {best_sig}: B0 sigma {b['info']['bd2gammagamma']['sigma_mev']:.0f} MeV  "
              + " | ".join(f"{s}: Z(B0) {b[s]['Z_B0']:.1f} Z(Bs) {b[s]['Z_Bs']:.1f} dB0/B0 {100 * b[s]['rel_prec']['B0']:.0f}% "
                           f"dBs/Bs {100 * b[s]['rel_prec']['Bs']:.1f}% UL(B0) {b[s]['ul_bf_B0']:.2e}" for s in ("none", "pi0_0p2_eta_1p0"))
              + f"  [S(B0) {b['none']['yields']['B0']:.0f}, S(Bs) {b['none']['yields']['Bs']:.0f}, Zbb {b['none']['yields']['zbb']:.3g} (raw {b['info']['zbb']['raw']}), pi0pi0 {b['none']['yields']['pi0pi0']:.0f}]")
    Path(a.out).write_text(json.dumps(res, indent=1, default=float) + "\n")
    if a.fig and not a.designs:
        plot(res, a.fig)


def plot(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    ds = [d for d in MAIN if d in res["designs"]]
    col = {"nominal": "#444444", "idea_delphes": "#257de0", "idea_crystal": "#f47230", "cld": "#00b894", "allegro": "#f2a600",
           "grainita": "#ee7fac", "best": "#7b5ea7"}
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    x = np.arange(len(ds)); w = 0.38
    for j, (scen, al) in enumerate((("none", 0.45), ("pi0_0p2_eta_1p0", 1.0))):
        b = [res["designs"][d]["cuts"][str(res["designs"][d].get("reference_cut", res["designs"][d]["best_cut_B0"]))][scen] for d in ds]
        axs[0].bar(x + (j - 0.5) * w, [v["Z_B0"] for v in b], w * 0.92, color=[col[d] for d in ds], alpha=al, edgecolor="white",
                   label="no veto" if j == 0 else "π0/η veto (0.2 / 1.0 GeV)")
        axs[1].bar(x + (j - 0.5) * w, [100 * v["rel_prec"]["Bs"] for v in b], w * 0.92, color=[col[d] for d in ds], alpha=al, edgecolor="white")
        axs[2].bar(x + (j - 0.5) * w, [v["ul_bf_B0"] for v in b], w * 0.92, color=[col[d] for d in ds], alpha=al, edgecolor="white")
    axs[0].axhline(5, color="#888", ls="--", lw=1); axs[0].text(len(ds) - 0.5, 5.2, "5σ", ha="right", fontsize=8, color="#666")
    axs[2].axhline(BF["bd2gammagamma"], color="#888", ls="--", lw=1); axs[2].text(-0.4, BF["bd2gammagamma"] * 1.05, "SM B(B0→γγ)", fontsize=8, color="#666")
    for ax, yl, tt in ((axs[0], "expected significance [σ]", "B0→γγ at SM (1.35×10⁻⁸), best BDT cut"),
                       (axs[1], "σ(B)/B [%]", "Bs→γγ at SM (2.96×10⁻⁷): precision"),
                       (axs[2], "expected 95% CL UL on B(B0→γγ)", "B0→γγ limit if absent")):
        ax.set_xticks(x); ax.set_xticklabels(ds, rotation=20, fontsize=8); ax.set_ylabel(yl); ax.set_title(tt, fontsize=10)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].legend(fontsize=8, frameon=False)
    fig.suptitle("Tera-Z, measured Z→bb̄ and Z→cc̄/ss̄/ud̄ backgrounds, v3 calorimeter emulation", fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=130)
    print("wrote", path)


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("collect"); c.add_argument("--out", required=True); c.add_argument("--workers", type=int, default=16)
    c.add_argument("--max-files", type=int, default=0); c.add_argument("--zqq", action="store_true", help="include Z->cc/ss/ud (zqq_v5_gg)")
    c.add_argument("--model", default=MODEL, help="model directory (training_summary.json + model.json)")
    c.add_argument("--recompute-scores", dest="recompute_scores", action="store_true", default=True,
                   help="recompute scores from features (default; required for the all-flavour model)")
    c.add_argument("--use-stored-scores", dest="recompute_scores", action="store_false",
                   help="use stored gg_bdt_score (historical Zbb-only cache)")
    n = sp.add_parser("analyze"); n.add_argument("--cands", required=True); n.add_argument("--out", required=True); n.add_argument("--fig")
    n.add_argument("--designs", nargs="*", default=None, help="subset of designs (for parallel scans); omit for all")
    n.add_argument("--slice-weight", type=float, default=SLICE_WEIGHT, help="4 reproduces the results before 2026-12-23")
    n.add_argument("--zqq-split", choices=["heldout", "all"], default="heldout",
                   help="heldout: light-flavour events not used in the BDT training; all: reproduces the results before 2026-12-24 "
                        "(correct only for a model trained without them)")
    n.add_argument("--workers", type=int, default=16)
    n.add_argument("--date", default=datetime.date.today().isoformat())
    a = ap.parse_args()
    collect(a) if a.cmd == "collect" else analyze(a)


if __name__ == "__main__":
    main()
