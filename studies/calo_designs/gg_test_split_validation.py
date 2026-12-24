#!/usr/bin/env python3
"""E4 cross-check: signal efficiency and SM reach from the frozen hash's test split.

The frozen 2026-12-10 fit used every truth-matched B0/Bs -> gamma gamma candidate,
including the 50% used to train the gamma gamma BDT.  This module repeats the
same fit with only test events for the B0/Bs signal efficiency and DSCB shape.
The frozen Z -> qq background, B0 -> pi0 pi0 yield and template, production
normalisation, veto factors and fit implementation are held fixed.  This is a
train-contamination isolation test, not a retraining or a new reference fit.

Exact key map (validated on sig_v5_calo_v3_gg):
  Stage-1 (sample, file, event row, event_entry, candidate_slot, gg_mass, truth)
  -> frozen cache on (sample, file, event, mass_nominal == gg_mass)
  -> stored BDT test scores on (sample, file, event_entry, candidate_slot).
``event`` is the candidate-row index within a file; it is not ``event_entry``.
The frozen cache was filtered before storage, so regenerating a compressed
per-event ``cumcount()`` candidate slot is invalid.

Split membership is train_mode_bdt.split_code(sample, file basename,
event_entry): hash 20261205 into train/validation/test.  These v3 files have
input_entry == event_entry on every candidate-bearing row; split membership must
still use event_entry, exactly as the frozen Zbb-slice code does.  Denominators
are every generated input event hashed per file, not 25% of 100,000 and not the
number of candidate rows.

Usage:
  myenv/bin/python studies/calo_designs/gg_test_split_validation.py \
      --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \
      --keys /tmp/rquaglia@cern.ch/gg_sm_reach/v3_candidate_keys.parquet \
      --scores-test /tmp/rquaglia@cern.ch/fcc_bdt_20261205/gg/scores_test.parquet \
      --frozen-json docs/data/gg_sm_reach_20261210.json \
      --out docs/data/gg_test_split_validation_20261211.json \
      --fig studies/calo_designs/figures/gg_test_split_validation.png
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "studies/mva"))

import gg_sm_reach as frozen  # noqa: E402
import train_mode_bdt as tm  # noqa: E402

SIGNALS = ("bd2gammagamma", "bs2gammagamma")
PEAK = "bd2pi0pi0"
SPLIT_NAMES = ("train", "validation", "test")
TEST = 2


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def signal_template(m, edges):
    """Frozen DSCB fit with a deterministic stability diagnostic.

    The reduced-statistics test-only sample is the only place where this is
    used. The frozen fitter and its returned shape are the estimators; when
    Nelder-Mead hits its iteration cap, one restart of the *same* objective
    checks whether the shape is stationary. Tail powers can be weakly
    constrained and the restart may also hit the cap, so the diagnostic
    never substitutes a different-tail solution for the frozen fit.

    The frozen fit receives the original dtype.  In particular, converting a
    float32 Parquet mass column to float64 changes its median/IQR initialisation
    and can move a weakly constrained fit to a different local solution.
    """
    from scipy.optimize import minimize
    import limit_reach as lr
    raw = np.asarray(m)
    tpl, shape = frozen.dscb_template(raw, edges)
    m = np.asarray(raw, dtype=float)
    m = m[(m > edges[0]) & (m < edges[-1])]
    initial = bool(shape["converged"])
    shape["initial_converged"] = initial
    shape["restart_attempted"] = not initial
    shape["restart_count"] = 0
    shape["restart_converged"] = None
    shape["restart_stable"] = None
    shape["nll_improvement"] = None
    if initial:
        return tpl, shape
    lo, hi = edges[0], edges[-1]
    grid = np.arange(lo, hi + 0.0005, 0.001)
    be = np.arange(lo, hi + 0.0025, 0.005)
    h, _ = np.histogram(m, bins=be)
    ctr = 0.5 * (be[1:] + be[:-1])

    def nll(p):
        mu, ls, la, lnl, ra, lnr = p
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            par = (mu, np.exp(ls), np.exp(la), 1. + np.exp(lnl),
                   np.exp(ra), 1. + np.exp(lnr))
            pdf = lr.dscb_pdf(grid, *par)
            v = (lr.dscb_pdf(ctr, *par) / np.trapezoid(pdf, grid)
                 * (grid[1] - grid[0]))
            out = -np.sum(h * np.log(np.maximum(v, 1.e-300)))
        return out if np.isfinite(out) else 1.e100

    p = np.array([shape["mu"], np.log(shape["sigma"]),
                  np.log(shape["alpha_l"]), np.log(shape["n_l"] - 1.),
                  np.log(shape["alpha_r"]), np.log(shape["n_r"] - 1.)])
    nll0 = nll(p)
    r = minimize(nll, p, method="Nelder-Mead",
                 options={"maxiter": 4000, "xatol": 1.e-5, "fatol": 1.e-4})
    shape["restart_count"] = 1
    shape["restart_converged"] = bool(r.success)
    shape["nll_improvement"] = float(nll0 - r.fun)
    # Same fit result within the likelihood tolerance is stable even if the
    # nominal simplex flag remains false. Do not replace the frozen shape.
    shape["restart_stable"] = bool(r.fun <= nll0 + 1.e-4)
    return tpl, shape


def veto_factors(design):
    """Named frozen veto factors, identical for all signal and test events."""
    veto = json.loads(
        (REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json").read_text()
    )["configs"]
    label = frozen.VETO_LABEL[
        design if design in frozen.VETO_LABEL else design.split("_ang")[0]]
    vc = next(x for x in veto[label]["combined"]
              if x["pi0_t"] == 0.2 and x["eta_t"] == 1.0)
    return (vc["signal_kept"]["bd2gammagamma"],
            vc["signal_kept"]["bs2gammagamma"], vc["zbb_kept"])


def build_keys(stage1_dir, out):
    """Read v3 Stage-1 files and retain the exact candidate/event key map."""
    import awkward as ak
    import uproot
    frames = []
    generated = {}
    for sample in SIGNALS + (PEAK,):
        paths = sorted(Path(stage1_dir, sample).glob("chunk_*.root"),
                       key=lambda p: int(p.stem.rsplit("_", 1)[1]))
        if not paths:
            raise FileNotFoundError(f"no Stage-1 files for {sample} in {stage1_dir}")
        for path in paths:
            with uproot.open(path) as f:
                a = f["events"].arrays(
                    ["event_entry", "input_entry", "gg_mass", "gg_truth_matched"])
                generated[f"{sample}/{path.name}"] = int(
                    f["eventsProcessed"].member("fVal"))
            n = ak.to_numpy(ak.num(a.gg_mass))
            frames.append(pd.DataFrame({
                "sample": sample,
                "file": path.name,
                "event": np.repeat(np.arange(len(n)), n),
                "candidate_slot": ak.to_numpy(ak.flatten(ak.local_index(a.gg_mass))),
                "event_entry": np.repeat(ak.to_numpy(a.event_entry), n),
                "input_entry": np.repeat(ak.to_numpy(a.input_entry), n),
                "gg_mass": ak.to_numpy(ak.flatten(a.gg_mass)),
                "truth": ak.to_numpy(ak.flatten(a.gg_truth_matched)),
            }))
    keys = pd.concat(frames, ignore_index=True)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    keys.to_parquet(out, index=False)
    meta = {"stage1_dir": str(stage1_dir), "generated": generated,
            "rows": len(keys), "input_entry_equals_event_entry": bool(
                np.all(keys.event_entry == keys.input_entry))}
    Path(str(out) + ".meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    return keys, meta


def generated_splits(keys_meta, samples=SIGNALS + (PEAK,)):
    """Hash every generated event, including events with no candidate row."""
    out = {}
    for sample in samples:
        counts = np.zeros(3, dtype=np.int64)
        per_file = []
        prefix = sample + "/"
        for key, n in sorted(keys_meta["generated"].items()):
            if not key.startswith(prefix):
                continue
            filename = key[len(prefix):]
            code = tm.split_code([sample] * n, [filename] * n, np.arange(n))
            c = np.bincount(code, minlength=3)
            counts += c
            per_file.append({"file": filename, "generated": n,
                             **{SPLIT_NAMES[i]: int(c[i]) for i in range(3)}})
        if not per_file:
            raise ValueError(f"no generated-event metadata for {sample}")
        out[sample] = {"generated": int(sum(x["generated"] for x in per_file)),
                       **{SPLIT_NAMES[i]: int(counts[i]) for i in range(3)},
                       "per_file": per_file}
    return out


def exact_join(cands, keys, scores_test=None):
    """Map frozen filtered cache rows to exact v3 keys using event and mass.

    Returns one row per frozen signal-cache candidate with the original key-side
    candidate_slot, event_entry, input_entry, split code and (when supplied) the
    stored test score from the separate sig_v5_mva_gg production.
    """
    required_c = {"sample", "file", "event", "mass_nominal", "truth", "score"}
    required_k = {"sample", "file", "event", "gg_mass", "candidate_slot",
                  "event_entry", "input_entry", "truth"}
    if not required_c <= set(cands) or not required_k <= set(keys):
        raise ValueError("candidate/key columns do not satisfy the E4 key contract")
    cs = cands[cands.kind == "signal"].drop(columns=["_merge"], errors="ignore")
    if cs.duplicated(["sample", "file", "event", "mass_nominal"]).any():
        raise ValueError("frozen cache mass key is not unique")
    if keys.duplicated(["sample", "file", "event", "gg_mass"]).any():
        raise ValueError("v3 candidate mass key is not unique")
    m = cs.merge(
        keys[["sample", "file", "event", "gg_mass", "candidate_slot",
              "event_entry", "input_entry", "truth"]],
        left_on=["sample", "file", "event", "mass_nominal"],
        right_on=["sample", "file", "event", "gg_mass"],
        how="left", validate="one_to_one", indicator="key_join",
        suffixes=("", "_key"))
    if not (m.key_join == "both").all():
        raise ValueError(f"unmatched frozen cache rows: {(m.key_join != 'both').sum()}")
    if not np.array_equal(m.truth.to_numpy(), m.truth_key.to_numpy()):
        raise ValueError("truth labels disagree after exact key join")
    m["split"] = tm.split_code(m["sample"], m.file, m.event_entry)
    if scores_test is not None:
        s = scores_test[scores_test.label == 1].drop(
            columns=["_merge"], errors="ignore")
        if s.duplicated(["sample", "file", "event_entry", "candidate_slot"]).any():
            raise ValueError("stored test score key is not unique")
        m = m.merge(
            s[["sample", "file", "event_entry", "candidate_slot", "score"]],
            on=["sample", "file", "event_entry", "candidate_slot"],
            how="left", validate="one_to_one", indicator="stored_join",
            suffixes=("", "_stored"))
        m["stored_score"] = m.score_stored
        keys_s = ["sample", "file", "event_entry", "candidate_slot"]
        absent = s.merge(m.loc[m.stored_join == "both", keys_s],
                         on=keys_s, how="left", indicator="frozen_match")
        absent = absent[absent.frozen_match == "left_only"]
        m.attrs["stored_signal_rows"] = int(len(s))
        m.attrs["stored_signal_rows_absent_from_frozen"] = int(len(absent))
        m.attrs["stored_signal_absent_score_min"] = (
            float(absent.score.min()) if len(absent) else None)
        m.attrs["stored_signal_absent_score_max"] = (
            float(absent.score.max()) if len(absent) else None)
        if len(absent) and absent.score.max() > 0.05:
            raise ValueError(
                "stored signal row above frozen 0.05 filter is absent")
        m = m.drop(columns=["score_stored"])
    else:
        m["stored_join"] = "not_supplied"
        m["stored_score"] = np.nan
    return m


def score_closure(m, cuts=(0.4, 0.9999, 0.99995)):
    """Compare recomputed v3 scores to the independent stored test scores.

    The frozen collector filtered candidates at score > 0.05, so stored test
    candidates at or below 0.05 are expected to have no frozen-cache row. All
    analysis working points are far above that filter.
    """
    z = m[m.stored_join == "both"]
    if not len(z):
        raise ValueError("no stored-score rows matched")
    delta = z.score - z.stored_score
    out = {"frozen_cache_rows": int(len(m)),
           "matched_stored_score_rows": int(len(z)),
           "frozen_cache_rows_without_stored_score": int(
               (m.stored_join == "left_only").sum()),
           "stored_signal_rows": int(
               m.attrs.get("stored_signal_rows", len(z))),
           "stored_signal_rows_absent_from_frozen": int(
               m.attrs.get("stored_signal_rows_absent_from_frozen", 0)),
           "stored_signal_absent_score_min": m.attrs.get(
               "stored_signal_absent_score_min"),
           "stored_signal_absent_score_max": m.attrs.get(
               "stored_signal_absent_score_max"),
           "max_abs_diff": float(np.max(np.abs(delta))),
           "mean_abs_diff": float(np.mean(np.abs(delta))),
           "discordant_at_cuts": {}}
    for cut in cuts:
        n = int(np.sum((z.score > cut) != (z.stored_score > cut)))
        out["discordant_at_cuts"][str(cut)] = n
    if out["max_abs_diff"] > 1.e-5 or any(out["discordant_at_cuts"].values()):
        raise ValueError(f"frozen and stored BDT score closure failed: {out}")
    if not np.all(z.split == TEST):
        raise ValueError("stored signal scores contain a non-test event")
    return out


def mass_column(frame, design):
    return "mass_nominal" if design == "nominal" else f"mass_{design}"


def unique_events(frame):
    if not len(frame):
        return 0
    return int(frame[["file", "event_entry"]].drop_duplicates().shape[0])


def signal_table(m, design, cut, generated, split=None):
    """Candidate rows, unique events and efficiency per generated decay."""
    mcol = mass_column(m, design)
    out = {}
    for sample in SIGNALS:
        q = m[(m["sample"] == sample) & (m.truth == 1) & (m.score > cut)]
        if split is not None:
            q = q[q.split == split]
        inr = q[(q[mcol] > frozen.RANGE[0]) & (q[mcol] < frozen.RANGE[1])]
        n = unique_events(inr)
        out[sample] = {"candidate_rows": int(len(inr)),
                       "unique_events": n,
                       "generated": int(generated[sample]),
                       "efficiency": n / generated[sample]}
    return out


def fixed_inputs(frozen_json):
    """Frozen background templates/yields; intentionally no background refit."""
    d = json.loads(Path(frozen_json).read_text())
    edges = np.arange(frozen.RANGE[0], frozen.RANGE[1] + 1.e-9, .02)
    bg = {}
    for design, payload in d["designs"].items():
        cuts = {}
        for cut, row in payload["cuts"].items():
            info = row["info"]
            # The frozen JSON stores the fitted Z slope and yield by flavour.
            z = info["zbb"]
            bt = np.zeros(len(edges) - 1)
            for flavour, slope in z["slope"].items():
                lo, hi = frozen.RANGE
                k = slope
                cdf = lambda x: ((math.exp(-k * lo) - np.exp(-k * x)) /
                                 (math.exp(-k * lo) - math.exp(-k * hi)))
                if flavour in z["expected_by_flavour"]:
                    bt += np.diff(cdf(edges)) * z["expected_by_flavour"][flavour]
            if bt.sum() <= 0:
                raise ValueError(f"cannot reconstruct Z template for {design} cut {cut}")
            bt /= bt.sum()
            cuts[cut] = {"background_template": bt,
                         "background_yield": z["expected"],
                         "pi0pi0_yield": info["pi0pi0"]["expected"],
                         "frozen_info": info,
                         "frozen_none": row["none"],
                         "frozen_veto": row["pi0_0p2_eta_1p0"]}
        bg[design] = {"best_cut": str(payload["best_cut_B0"]), "cuts": cuts}
    return d, bg


def peak_template(m, design, cut):
    """Frozen B0 -> pi0 pi0 KDE template, for all-signal closure only."""
    import limit_reach as lr
    mcol = mass_column(m, design)
    p = m[(m["sample"] == PEAK) & (m.score > cut)]
    pin = p[(p[mcol] > frozen.RANGE[0]) & (p[mcol] < frozen.RANGE[1])]
    edges = np.arange(frozen.RANGE[0], frozen.RANGE[1] + 1.e-9, .02)
    return (lr.smooth_template(pin[mcol].to_numpy(), edges) if len(pin)
            else np.zeros(len(edges) - 1))

def _dscb_info(tpl, shape):
    """Shape metadata; an infinite alpha is the no-tail Gaussian limit."""
    def finite_or_none(key):
        value = float(shape[key])
        return value if np.isfinite(value) else None

    info = {
        "sigma_mev": 1000 * shape["sigma"],
        "mu_gev": shape["mu"], "n_fit": shape["n_fit"],
        "alpha_l": finite_or_none("alpha_l"), "n_l": finite_or_none("n_l"),
        "alpha_r": finite_or_none("alpha_r"), "n_r": finite_or_none("n_r"),
        "right_tail_gaussian_limit": not np.isfinite(shape["alpha_r"]),
        "template_finite": bool(np.all(np.isfinite(tpl))),
        "template_sum": float(np.sum(tpl)),
        "template_min": float(np.min(tpl)),
        "dscb_converged": bool(shape["converged"]),
        "dscb_initial_converged": bool(shape["initial_converged"]),
        "dscb_restart_count": int(shape["restart_count"]),
        "dscb_restart_converged": shape.get("restart_converged"),
        "dscb_restart_stable": shape.get("restart_stable"),
        "dscb_nll_improvement": shape.get("nll_improvement")}
    if not info["template_finite"] or not np.isclose(
            info["template_sum"], 1., rtol=0, atol=1.e-10):
        raise ValueError(f"invalid DSCB template: {info}")
    if info["template_min"] < 0:
        raise ValueError(f"negative DSCB template: {info}")
    return info


def evaluate(m, frozen_doc, fixed, design, cut, generated, split=None):
    import limit_reach as lr  # noqa: F401  (ensures frozen DSCB PDF is importable)
    edges = np.arange(frozen.RANGE[0], frozen.RANGE[1] + 1.e-9, .02)
    f = fixed[design]["cuts"][str(cut)]
    mcol = mass_column(m, design)
    comps, yields, info = [], [], {}
    for sample in SIGNALS:
        q = m[(m["sample"] == sample) & (m.truth == 1) & (m.score > cut)]
        if split is not None:
            q = q[q.split == split]
        inr = q[(q[mcol] > frozen.RANGE[0]) & (q[mcol] < frozen.RANGE[1])]
        eff = unique_events(inr) / generated[sample]
        tpl, shape = (signal_template(inr[mcol].to_numpy(), edges)
                      if split is not None else
                      frozen.dscb_template(inr[mcol].to_numpy(), edges))
        if split is None:
            shape["initial_converged"] = bool(shape["converged"])
            shape["restart_count"] = 0
        n_parent = frozen_doc["inputs"]["n_B0" if sample.startswith("bd") else "n_Bs"]
        comps.append(tpl)
        yields.append(n_parent * frozen.BF[sample] * eff)
        info[sample] = {"eff": eff, **_dscb_info(tpl, shape)}
    comps.append(f["background_template"])
    yields.append(f["background_yield"])
    # Frozen peaking-fake yield and template at the same BDT cut. The template
    # comes from all stored signal candidates, exactly as in the frozen fit.
    comps.append(peak_template(m, design, cut))
    yields.append(f["pi0pi0_yield"])
    info["background"] = {"expected": f["background_yield"],
                          "raw": f["frozen_info"]["zbb"]["raw"]}
    info["pi0pi0"] = {"expected": f["pi0pi0_yield"],
                      "raw_frozen": f["frozen_info"]["pi0pi0"]["raw"]}
    row = {}
    for scenario in ("none", "pi0_0p2_eta_1p0"):
        y = list(yields)
        if scenario != "none":
            if split is None:
                source = f["frozen_veto"]
                # Recover the factors from frozen yields (the exact stored ones).
                y[0] *= source["yields"]["B0"] / f["frozen_none"]["yields"]["B0"]
                y[1] *= source["yields"]["Bs"] / f["frozen_none"]["yields"]["Bs"]
                y[2] *= source["yields"]["zbb"] / f["frozen_none"]["yields"]["zbb"]
            else:
                # Same named frozen factors; do not remeasure veto on test events.
                b0_veto, bs_veto, z_veto = veto_factors(design)
                y[0] *= b0_veto
                y[1] *= bs_veto
                y[2] *= z_veto
        o = frozen.asimov(comps, y)
        o["yields"] = {"B0": y[0], "Bs": y[1], "zbb": y[2], "pi0pi0": y[3]}
        o["ul_bf_B0"] = o["ul_events_B0"] / max(y[0] / frozen.BF["bd2gammagamma"], 1.e-30)
        o["rel_prec"] = {"B0": o["sigma_N"]["B0"] / max(y[0], 1.e-30),
                         "Bs": o["sigma_N"]["Bs"] / max(y[1], 1.e-30)}
        row[scenario] = o
    return row, info


def closure_checks(m, frozen_doc, fixed, generated, design="best"):
    """Reproduce frozen efficiencies and selected results with all signal events."""
    d = frozen_doc["designs"][design]
    cut = d["best_cut_B0"]
    f = d["cuts"][str(cut)]
    table = signal_table(m, design, cut, generated)
    eff = {s: table[s]["efficiency"] for s in SIGNALS}
    for s in SIGNALS:
        expected = f["info"][s]["eff"]
        if abs(eff[s] - expected) > 1.e-12:
            raise ValueError(f"frozen efficiency closure failed for {s}: {eff[s]} != {expected}")
    row, info = evaluate(m, frozen_doc, fixed, design, cut, generated,
                         split=None)
    checks = {"design": design, "cut": cut, "efficiencies": eff,
              "efficiency_match": True, "yields": {}, "Z_B0": {}, "Z_Bs": {}}
    for scenario in ("none", "pi0_0p2_eta_1p0"):
        for key in ("B0", "Bs", "zbb", "pi0pi0"):
            a = row[scenario]["yields"][key]
            b = f[scenario]["yields"][key]
            if not np.isclose(a, b, rtol=2.e-10, atol=1.e-8):
                raise ValueError(f"frozen yield closure failed: {design} {scenario} {key}: {a} != {b}")
        for key in ("Z_B0", "Z_Bs", "ul_bf_B0"):
            a, b = row[scenario][key], f[scenario][key]
            if not np.isclose(a, b, rtol=2.e-6, atol=1.e-10):
                raise ValueError(f"frozen fit closure failed: {design} {scenario} {key}: {a} != {b}")
        checks["yields"][scenario] = row[scenario]["yields"]
        checks["Z_B0"][scenario] = row[scenario]["Z_B0"]
        checks["Z_Bs"][scenario] = row[scenario]["Z_Bs"]
    return checks


def run(a):
    if a.keys:
        keys = pd.read_parquet(a.keys)
        meta_path = Path(str(a.keys) + ".meta.json")
        if not meta_path.exists():
            raise FileNotFoundError(f"{meta_path} needed for exact generated denominators")
        keys_meta = json.loads(meta_path.read_text())
    else:
        keys, keys_meta = build_keys(a.stage1_dir, a.out + ".keys.parquet")
    cands = pd.read_parquet(a.cands)
    scores = pd.read_parquet(a.scores_test) if a.scores_test else None
    m = exact_join(cands, keys, scores)
    generated_detail = generated_splits(keys_meta)
    generated = {s: generated_detail[s]["test"] for s in SIGNALS}
    generated_all = {s: generated_detail[s]["generated"] for s in SIGNALS}
    frozen_doc, fixed = fixed_inputs(a.frozen_json)
    closure = closure_checks(m, frozen_doc, fixed, generated_all, a.closure_design)
    result = {
        "status": "test_only_signal_scenario_not_frozen",
        "purpose": "isolate signal-training contamination; frozen background and peaking fake fixed",
        "frozen_reference": str(a.frozen_json),
        "inputs": {"cands": a.cands, "keys": a.keys, "scores_test": a.scores_test,
                   "frozen_json": a.frozen_json,
                   "sha256": {str(p): sha256(p) for p in (a.cands, a.frozen_json)
                               if Path(p).is_file()}},
        "split": {"method": "train_mode_bdt.split_code(20261205, sample, file basename, event_entry)",
                  "input_entry_equals_event_entry": bool(
                      np.all(keys.event_entry == keys.input_entry)),
                  "generated": generated_detail,
                  "stored_score": score_closure(m) if scores is not None else None,
                  "candidate_rows": {}, "selected_candidate_rows": {}},
        "frozen_closure": closure,
        "designs": {},
        "limitations": [
            "Only B0/Bs signal efficiency and DSCB use test events; Z -> qq remains the frozen test-slice/soft sample.",
            "B0 -> pi0 pi0 yield and template remain frozen, so its training contamination is not removed here.",
            "Veto factors remain the frozen factorised pi0_0p2_eta_1p0 scenario, not PI-endorsed.",
            "Test-only signal shapes have fewer events; DSCB tails and Asimov errors must be compared, not assumed equivalent.",
            "No retraining, no new flavour-tag selection, no detector systematics and no E5 nuisance fit.",
        ],
    }
    for sample in SIGNALS + (PEAK,):
        q = m[m["sample"] == sample]
        result["split"]["candidate_rows"][sample] = {
            "all": int(len(q)),
            **{SPLIT_NAMES[i]: int((q.split == i).sum()) for i in range(3)}}
        truth = q[q.truth == 1]
        result["split"]["candidate_rows"][sample]["truth_matched"] = {
            "all": int(len(truth)),
            **{SPLIT_NAMES[i]: int((truth.split == i).sum()) for i in range(3)}}
    for design in frozen_doc["designs"]:
        if mass_column(m, design) not in m:
            continue
        d = frozen_doc["designs"][design]
        frozen_best = d["best_cut_B0"]
        cuts = sorted({float(c) for c in d["cuts"]} | {float(frozen_best)})
        r = {"frozen_best_cut_B0": frozen_best, "cuts": {}}
        for cut in cuts:
            if str(cut) not in fixed[design]["cuts"]:
                continue
            row, info = evaluate(m, frozen_doc, fixed, design, cut, generated,
                                 split=TEST)
            r["cuts"][str(cut)] = {
                "info": info, "none": row["none"],
                "pi0_0p2_eta_1p0": row["pi0_0p2_eta_1p0"],
                "signal_efficiency": signal_table(m, design, cut, generated, TEST)}
            result["split"]["selected_candidate_rows"][f"{design}|{cut}"] = {
                s: r["cuts"][str(cut)]["signal_efficiency"][s]["candidate_rows"]
                for s in SIGNALS}
        # Keep the frozen working point for a clean contamination comparison;
        # also show the test-only maximum so a working-point change is visible.
        test_best = max((c for c in r["cuts"]),
                        key=lambda c: r["cuts"][c]["pi0_0p2_eta_1p0"]["Z_B0"])
        r["test_best_cut_B0"] = float(test_best)
        b = r["cuts"][str(frozen_best)]
        r["frozen_working_point_comparison"] = {
            "cut": frozen_best,
            "frozen": {"Z_B0": d["cuts"][str(frozen_best)]["pi0_0p2_eta_1p0"]["Z_B0"],
                       "Z_Bs": d["cuts"][str(frozen_best)]["pi0_0p2_eta_1p0"]["Z_Bs"],
                       "ul_bf_B0": d["cuts"][str(frozen_best)]["pi0_0p2_eta_1p0"]["ul_bf_B0"],
                       "rel_prec": d["cuts"][str(frozen_best)]["pi0_0p2_eta_1p0"]["rel_prec"],
                       "sigma_mev": d["cuts"][str(frozen_best)]["info"]["bd2gammagamma"]["sigma_mev"]},
            "test_only": {"Z_B0": b["pi0_0p2_eta_1p0"]["Z_B0"],
                           "Z_Bs": b["pi0_0p2_eta_1p0"]["Z_Bs"],
                           "ul_bf_B0": b["pi0_0p2_eta_1p0"]["ul_bf_B0"],
                           "rel_prec": b["pi0_0p2_eta_1p0"]["rel_prec"],
                           "sigma_mev": b["info"]["bd2gammagamma"]["sigma_mev"]}}
        result["designs"][design] = r
        fcomp = r["frozen_working_point_comparison"]
        print(f"{design:16s} cut {frozen_best}: frozen Z(B0) {fcomp['frozen']['Z_B0']:.3f} "
              f"test-only {fcomp['test_only']['Z_B0']:.3f}; "
              f"Z(Bs) {fcomp['frozen']['Z_Bs']:.3f} -> {fcomp['test_only']['Z_Bs']:.3f}")
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(result, indent=1, default=float) + "\n")
    print("wrote", a.out)
    if a.fig:
        plot(result, a.fig)
    return result


def plot(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    designs = [d for d in frozen.MAIN if d in res["designs"]]
    labels = ["frozen", "test-only"]
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.5))
    x = np.arange(len(designs)); width = .36
    for j, key in enumerate(("frozen", "test_only")):
        rows = [res["designs"][d]["frozen_working_point_comparison"][key] for d in designs]
        axs[0].bar(x + (j - .5) * width, [r["Z_B0"] for r in rows], width,
                   label=labels[j], color="#bbb" if j == 0 else "#257de0")
        axs[1].bar(x + (j - .5) * width, [100 * r["rel_prec"]["Bs"] for r in rows],
                   width, color="#bbb" if j == 0 else "#257de0")
        axs[2].bar(x + (j - .5) * width, [r["sigma_mev"] for r in rows],
                   width, color="#bbb" if j == 0 else "#257de0")
    axs[0].axhline(5, ls="--", color="#666", lw=1)
    for ax, ylabel, title in zip(
            axs, ("expected Z(B⁰) [σ]", "σ(Bₛ)/Bₛ [%]", "B⁰ DSCB σ [MeV]"),
            ("B⁰→γγ expected significance", "Bₛ→γγ statistical precision",
             "Signal lineshape at frozen working point")):
        ax.set_xticks(x); ax.set_xticklabels(designs, rotation=20, fontsize=8)
        ax.set_ylabel(ylabel); ax.set_title(title, fontsize=10)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axs[0].legend(frameon=False)
    fig.suptitle("E4: frozen all-signal fit vs test-only B⁰/Bₛ signal inputs (π⁰/η veto scenario)")
    fig.tight_layout(); Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    print("wrote", path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cands", required=True)
    p.add_argument("--keys", help="v3_candidate_keys.parquet plus .meta.json")
    p.add_argument("--stage1-dir", help="build keys from this sig_v5_calo_v3_gg/stage1 directory")
    p.add_argument("--scores-test", help="stored test scores for independent closure only")
    p.add_argument("--frozen-json", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--fig")
    p.add_argument("--closure-design", default="best")
    a = p.parse_args()
    if not a.keys and not a.stage1_dir:
        p.error("provide --keys or --stage1-dir")
    run(a)


if __name__ == "__main__":
    main()