#!/usr/bin/env python3
"""E5 pilot checkpoint: simultaneous B0/Bs -> gamma gamma likelihood with named nuisances.

Status ``e5_pilot_not_frozen``.  Nothing here replaces or edits the frozen 2026-12-10 reach
(``gg_sm_reach.py`` + ``docs/data/gg_sm_reach_20261210.json``); the frozen result is reproduced
first (closure) and the nuisance-enabled likelihoods are *new named scenarios* built on the same
bin templates, yields and veto factors.

Inputs (read only, no scan and no recollection)
  --cands         frozen candidate cache (Parquet) + its ``.meta.json`` sidecar (generated-event counts)
  --frozen-json   docs/data/gg_sm_reach_20261210.json  (closure target)
  --reference     config/radiative_bf_reference.json    (N_Z, Z branching fractions, B(B0->pi0pi0) +- error)
  --theory-config config/gg_b0_bs_theory_20261211.json  (E1: relative production errors/correlation)
  --veto-json     docs/data/gg_pi0_veto_designs_angular_20261206.json (named veto factors)

Reconstruction and closure
  For each working point the B0 and Bs DSCB templates and efficiencies, the fixed B0->pi0pi0 KDE
  template/yield and the per-flavour Z exponentials are rebuilt from the cache with the frozen
  functions (native float32 mass dtype is preserved; a float64 cast moves weakly constrained DSCB
  fits).  Closure then compares efficiencies, DSCB mu/sigma, raw counts, per-flavour slopes and
  weighted yields, scenario yields, the frozen Nelder-Mead estimator (``gg_sm_reach.asimov``) and the
  gradient-based engine of this module (nuisances off) with the frozen JSON.  Any mismatch beyond the
  stated tolerances raises ``ClosureError``; no JSON is written.

Conventions reproduced from the frozen fit (labelled in the output)
  * Z = sqrt(2 Delta NLL) on the Asimov data, other free components profiled, pi0pi0 fixed.
  * sigma_N from the inverse expected-information (Fisher) matrix of the free yields at the Asimov point;
    rel_prec = sigma_N / yield (veto scenario yields).
  * expected B0 "UL" = max(1.96 sigma_N(B0 | B0 = 0 Asimov), 3 events), converted with
    BF_SM / (N_B0 eff veto).  It is an Asimov expectation, not an observed limit; 1.96 sigma is the
    asymptotic median expected CLs 95% limit (p_mu = 0.025 at p_b = 1/2), not a 1.645 sigma CLs+b bound.

Likelihood
  Poisson, 70 bins of 20 MeV in 4.6-6.0 GeV, expectation
    mu_i = S_d mu_B0 e^{x_b+x_fd} T_d + S_s mu_Bs e^{x_b+x_fs} T_s
         + e^{ln_Z} sum_f Y_f m_f T_f(k_f + dk_f) + N_pp e^{x_ppBF+x_ppMC+x_b+x_fd} T_pp
  with free strengths mu_B0, mu_Bs and named Gaussian (log-normal for yields) nuisance groups:
    production      B(Z->bb), f_d, f_s: E1 relative errors at the frozen centres, rho(f_d,f_s) = -0.633.
                    Shared by B0, Bs, the Z->bb flavour and B0->pi0pi0.  N_Z has no uncertainty (E1).
    z_fractions     B(Z->cc), PDG down-type average (Zss; part of Zud) and up-type average (Zud = up + down).
                    PDG-input correlations are NOT in the repository and are not invented: bb, cc,
                    up and down inputs are independent; the zss-zud correlation arises only from the
                    repository's equal-down-type mapping.
    z_mc_yield      finite-MC yield of each flavour, sigma = 1/sqrt(n_eff) with the Kish effective count
                    (sum w)^2/sum w^2 of the weighted candidates (Zbb mixes weights 1 and 4).  Gaussian-in-log
                    approximation; only applied when n_eff >= --min-effective-count, otherwise the flavour
                    is kept at its frozen composition and flagged.
    z_mc_shape      finite-MC uncertainty of each exponential slope (weighted sandwich variance).
    pi0pi0          measured B(B0->pi0pi0) = (1.46 +- 0.19)e-6 (PDG 2026, config/radiative_bf_reference.json)
                    and the binomial MC efficiency uncertainty.  The repository carries NO uncertainty
                    for B(pi0->gamma gamma): none is added.  The KDE shape stays fixed.
    signal_response COMMON relative mass-scale and resolution-scale of both signal DSCBs.  No calibration
                    exists in the repository: the prior widths are hypothesis-only stress inputs unless
                    a ``--response-calibration`` JSON with status ``calibrated`` and a source is supplied.
  Total Z normalisation stays free (data-driven, as in the frozen fit) unless ``--z-total constrained``.
  The SM theory uncertainty of B(B0/Bs -> gamma gamma) is NOT part of any likelihood; it is reported only
  as context next to the experimental precision.  No control regions or new peaking components exist.

Named likelihoods: ``frozen_baseline`` (stat only; reproduces the frozen numbers) and ``e5_constrained``
(all groups), plus cumulative / one-at-a-time ladders.  Each reports Z, the full 2x2 signal-strength
covariance, sigma(log mu_Bs/mu_B0) (HFLAV fragmentation included once, inside the production group) and both UL conventions.

Toys are small, deterministic (SeedSequence-spawned per-toy streams) exploratory checks of bias, Wald
coverage and convergence.  ``nominal_aux`` toys are conditional on nominal auxiliary measurements;
``fluctuating_aux`` toys redraw them from the prior.  Every fit failure is counted by reason; boundary
(mu_hat = 0) fits are excluded from the Wald-coverage denominator and counted.  ``--toy-q0`` adds the
mu = 0 null fits (sqrt(q0) summaries).  Wald coverage is not discovery/limit calibration and tiny N does
not calibrate anything.

Output (strict JSON; non-finite numbers become null and are counted in ``json_non_finite_replaced_by_null``):
  inputs / reference_inputs / response / conventions / limitations, ``points`` (closure metrics, rebuilt
  templates summary, per-scenario baseline + constrained likelihoods, ladders, stress, toys) and a compact
  ``summary`` (Z, relative precision, 2x2 strength covariance, sigma(ln mu_Bs/mu_B0), UL per likelihood).
Exit status 2 and no JSON when the frozen closure fails.

Usage:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_simultaneous_fit.py \
      --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \
      --frozen-json docs/data/gg_sm_reach_20261210.json \
      --points best idea_crystal --toys 40 --seed 20261211 --out /tmp/rquaglia@cern.ch/e5_pilot.json
"""
import argparse
import hashlib
import json
import math
import platform
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))

import gg_sm_reach as frozen  # noqa: E402

SCHEMA_VERSION = 1
STATUS = "e5_pilot_not_frozen"
SIGNALS = ("bd2gammagamma", "bs2gammagamma")
PEAK = "bd2pi0pi0"
FLAVOURS = ("zbb", "zcc", "zss", "zud")
SCENARIOS = ("none", "pi0_0p2_eta_1p0")
BIN_WIDTH = 0.02
UL_SIGMA = 1.96
UL_FLOOR_EVENTS = 3.0
POIS = ("mu_B0", "mu_Bs")
GROUPS = ("production", "z_fractions", "z_mc_yield", "z_mc_shape", "pi0pi0", "signal_response")
ALL_PARAMS = ("mu_B0", "mu_Bs", "ln_Z_total", "x_B_Zbb", "x_f_d", "x_f_s", "x_B_Zcc", "x_B_down",
              "x_B_up", "x_pp_bf", "x_pp_mc", "x_mc_zbb", "x_mc_zcc", "x_mc_zss", "x_mc_zud",
              "dk_zbb", "dk_zcc", "dk_zss", "dk_zud", "s_mass", "s_res")
PARAM_GROUP = {"mu_B0": "poi", "mu_Bs": "poi", "ln_Z_total": "z_total",
               "x_B_Zbb": "production", "x_f_d": "production", "x_f_s": "production",
               "x_B_Zcc": "z_fractions", "x_B_down": "z_fractions", "x_B_up": "z_fractions",
               "x_pp_bf": "pi0pi0", "x_pp_mc": "pi0pi0",
               **{f"x_mc_{f}": "z_mc_yield" for f in FLAVOURS},
               **{f"dk_{f}": "z_mc_shape" for f in FLAVOURS},
               "s_mass": "signal_response", "s_res": "signal_response"}
LADDER = (("production",), ("z_fractions",), ("z_mc_yield",), ("z_mc_shape",), ("pi0pi0",),
          ("signal_response",))

CLOSURE_TOL = {
    "efficiency": {"atol": 1.e-12},
    "dscb": {"rtol": 1.e-9},
    "yield": {"rtol": 2.e-10},
    "slope": {"rtol": 1.e-9},
    "template": {"atol": 1.e-12},
    # frozen Nelder-Mead stops at fatol=1e-11 on 2 dNLL / N, so the frozen Z carries ~1e-8 relative noise
    # (largest closure deviation seen on best:0.9999 was 1.6e-8); the exact engine is held to 1e-6.
    "z_reference_estimator": {"rtol": 1.e-8},
    "z_engine": {"rtol": 1.e-6},
    "fisher": {"rtol": 1.e-9},
}


class ClosureError(RuntimeError):
    """Reconstructed frozen quantities do not reproduce the frozen JSON."""


class ModelError(ValueError):
    """Invalid likelihood configuration or input."""


# ----------------------------------------------------------------------------- small helpers
def read_json(path):
    return json.loads(Path(path).read_text())


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def bin_edges():
    return np.arange(frozen.RANGE[0], frozen.RANGE[1] + 1.e-9, BIN_WIDTH)


def mass_column(design):
    return "mass_nominal" if design == "nominal" else f"mass_{design}"


def effective_count(weights):
    """Kish effective count (sum w)^2 / sum w^2 of a weighted MC sample."""
    w = np.asarray(weights, dtype=float)
    s, s2 = float(w.sum()), float(np.sum(w * w))
    if not (s2 > 0.0 and math.isfinite(s2)):
        return 0.0
    return s * s / s2


def wilson(k, n, z=1.0):
    """Wilson score interval of a binomial proportion (z=1: 68.27%)."""
    if n <= 0:
        return None, None
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


# ----------------------------------------------------------------------------- templates
def dscb_bins(edges, shape, mu=None, sigma=None, derivatives=False):
    """Frozen DSCB bin probabilities (1 MeV trapezoid grid) at (mu, sigma) with fixed tails.

    Same arithmetic as ``gg_sm_reach.dscb_template``/``limit_reach.dscb_pdf``; with ``derivatives``
    also returns dT/dmu and dT/dsigma (analytic, through the same trapezoid/interpolation).
    """
    mu = shape["mu"] if mu is None else mu
    sigma = shape["sigma"] if sigma is None else sigma
    al, nl, ar, nr = (float(shape[k]) for k in ("alpha_l", "n_l", "alpha_r", "n_r"))
    lo, hi = edges[0], edges[-1]
    grid = np.arange(lo, hi + 0.0005, 0.001)
    t = (grid - mu) / sigma
    pdf = np.exp(-0.5 * t * t)
    left, right = t < -al, t > ar
    pdf[left] = np.exp(nl * np.log(nl / al) - 0.5 * al * al - nl * np.log(nl / al - al - t[left]))
    pdf[right] = np.exp(nr * np.log(nr / ar) - 0.5 * ar * ar - nr * np.log(nr / ar - ar + t[right]))
    dx = np.diff(grid)
    cum = np.concatenate([[0.], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * dx)])
    norm = cum[-1]
    cdf = cum / norm
    tpl = np.diff(np.interp(edges, grid, cdf))
    if not derivatives:
        return tpl
    dlog = -t
    dlog[left] = nl / (nl / al - al - t[left])
    dlog[right] = -nr / (nr / ar - ar + t[right])
    out = []
    for dt in (-1.0 / sigma, -t / sigma):
        dpdf = pdf * dlog * dt
        dcum = np.concatenate([[0.], np.cumsum(0.5 * (dpdf[1:] + dpdf[:-1]) * dx)])
        dcdf = (dcum - cdf * dcum[-1]) / norm
        out.append(np.diff(np.interp(edges, grid, dcdf)))
    return tpl, out[0], out[1]


def expo_bins(edges, k, derivative=False):
    """Bin probabilities of exp(-k m) on the fit range and d/dk, stable for k -> 0."""
    lo, hi = edges[0], edges[-1]
    width = hi - lo
    u = np.asarray(edges, dtype=float) - lo
    a = k * width
    if abs(a) < 1.e-4:
        s = u / width
        poly = 1. / 12. - s / 4. + s * s / 6.
        cdf = s + 0.5 * a * s * (1. - s) + a * a * s * poly
        dcdf = width * (0.5 * s * (1. - s) + 2. * a * s * poly)
    else:
        num, den = np.expm1(-k * u), np.expm1(-a)
        cdf = num / den
        dcdf = (-u * (1. + num) * den + width * num * (1. + den)) / (den * den)
    p = np.diff(cdf)
    return (p, np.diff(dcdf)) if derivative else p


def expo_moments(k, width):
    """Mean and variance of u in [0, width] for density proportional to exp(-k u)."""
    a = k * width
    if abs(a) < 0.05:
        a2 = a * a
        mean = width * (0.5 - a / 12. + a ** 3 / 720. - a ** 5 / 30240.)
        var = width * width * (1. / 12. - a2 / 240. + a2 * a2 / 6048. - a2 ** 3 / 172800.)
    else:
        mean = 1. / k - width / np.expm1(a)
        var = 1. / (k * k) - width * width / (4. * np.sinh(0.5 * a) ** 2)
    return float(mean), float(var)


def slope_sigma(mass, weights, slope, lo, hi):
    """Sandwich sampling error of the weighted exponential slope MLE (fixed MC weights)."""
    m = np.asarray(mass, dtype=float)
    w = np.asarray(weights, dtype=float)
    keep = (m > lo) & (m < hi)
    m, w = m[keep], w[keep]
    mean_u, var_u = expo_moments(slope, hi - lo)
    info = float(w.sum()) * var_u
    if not (info > 0.0 and math.isfinite(info)):
        return None
    score = (m - lo) - mean_u
    return math.sqrt(float(np.sum((w * score) ** 2))) / info


# ----------------------------------------------------------------------------- reference inputs
def load_reference(reference_path, theory_path):
    """Frozen conventions, measured pi0pi0 BF and E1 production priors, with explicit gaps."""
    ref = read_json(reference_path)
    theory = read_json(theory_path)
    pdg = theory["sources"]["pdg_2026_z"]
    hf = theory["sources"]["hflav_z_fractions"]

    def rel(err, val):
        return float(err) / float(val)

    pp = ref["modes"]["B0_pi0pi0"]
    up0 = float(ref["B_Zud"]) - float(ref["B_Zss"])
    if abs(up0 - float(pdg["B_Z_up_type_average"])) > 1.e-12:
        raise ModelError("Zud != up-type + down-type average in the reference/E1 inputs")
    sm = theory["sm_branching_fractions"]
    return {
        "n_z": ref["N_Z"], "b_zbb": ref["B_Zbb"], "two_b": ref["two_b_hadrons"],
        "f_d": ref["f_d"]["value"], "f_s": ref["f_s"]["value"],
        "z_bf": {"zcc": ref["B_Zcc"], "zss": ref["B_Zss"], "zud": ref["B_Zud"]},
        "z_up_down_weights": {"up": up0 / ref["B_Zud"], "down": float(ref["B_Zss"]) / ref["B_Zud"]},
        "b_pi0_gg": ref["B_pi0_gg"]["value"],
        "b_pi0_gg_error": ref["B_pi0_gg"].get("error"),
        "pi0pi0_bf": {"value": pp["value"], "error": pp.get("error"), "source": pp.get("source")},
        "bpi": pp["value"] * ref["B_pi0_gg"]["value"] ** 2,
        "priors_rel": {
            "B_Zbb": rel(pdg["B_Zbb_error"], pdg["B_Zbb"]),
            "f_d": rel(hf["f_d_error"], hf["f_d"]),
            "f_s": rel(hf["f_s_error"], hf["f_s"]),
            "B_Zcc": rel(pdg["B_Zcc_error"], pdg["B_Zcc"]),
            "B_down": rel(pdg["B_Z_down_type_average_error"], pdg["B_Z_down_type_average"]),
            "B_up": rel(pdg["B_Z_up_type_average_error"], pdg["B_Z_up_type_average"]),
            "pi0pi0_bf": (None if pp.get("error") is None else rel(pp["error"], pp["value"])),
        },
        "corr_f_d_f_s": hf["correlation_f_d_f_s"],
        "sm_theory": {k: {"value": sm[k]["tagged_time_integrated"]["value"],
                          "error_up": sm[k]["tagged_time_integrated"]["error_up"],
                          "error_down": sm[k]["tagged_time_integrated"]["error_down"]}
                      for k in ("B0", "Bs")},
        "provenance": {
            "production_scenario": "frozen_centers_relative_errors",
            "note": "E1 absolute errors are converted to relative errors at the sourced E1 centres and "
                    "applied at the frozen centres (B_Zbb 0.15, f_d 0.4, f_s 0.1); sourced centres are not used.",
            "pdg_2026_z": pdg.get("citation"), "hflav_z_fractions": hf.get("citation"),
            "pi0pi0_bf_source": pp.get("source"),
            "b_pi0_gg_source": ref["B_pi0_gg"].get("source"),
            "b_pi0_gg_uncertainty": "absent from the repository; no uncertainty is invented",
            "n_z": "scenario assumption without uncertainty (E1)",
            "flavour_fraction_correlations": "not available in the repository; PDG bb, cc, up and down "
                                             "inputs treated as independent",
        },
    }


def load_response_calibration(path):
    """Optional common response prior widths; strict schema, ``calibrated`` needs a source."""
    d = read_json(path)
    status = d.get("status")
    if status not in ("calibrated", "hypothesis_only"):
        raise ModelError(f"{path}: status must be 'calibrated' or 'hypothesis_only'")
    if status == "calibrated" and not str(d.get("source", "")).strip():
        raise ModelError(f"{path}: a calibrated response needs a non-empty 'source'")
    out = {"status": status, "source": d.get("source"), "path": str(path)}
    for key in ("mass_scale_relative_sigma", "resolution_relative_sigma"):
        v = d.get(key)
        if v is None or not math.isfinite(float(v)) or float(v) < 0:
            raise ModelError(f"{path}: {key} must be a finite non-negative number")
        out[key] = float(v)
    return out


def veto_factors(design, veto_json):
    veto = read_json(veto_json)["configs"]
    label = frozen.VETO_LABEL[design if design in frozen.VETO_LABEL else design.split("_ang")[0]]
    vc = next(x for x in veto[label]["combined"] if x["pi0_t"] == 0.2 and x["eta_t"] == 1.0)
    return {"bd2gammagamma": vc["signal_kept"]["bd2gammagamma"],
            "bs2gammagamma": vc["signal_kept"]["bs2gammagamma"], "zbb": vc["zbb_kept"]}


# ----------------------------------------------------------------------------- point reconstruction
@dataclass
class Point:
    design: str
    cut: float
    edges: np.ndarray
    production: dict
    generated: dict
    signal: dict            # sample -> eff, rows, unique_events, shape, template, yield (no veto)
    pi0pi0: dict            # template, rows, unique_events, yield (never scaled by the veto)
    z: dict                 # flavour -> slope, expected, raw, n_eff, slope_sigma, weights, template
    z_combined: np.ndarray  # frozen combined Z template
    z_total: float          # frozen total Z yield (incl. the frozen MC-limited rule)
    z_raw_total: int
    z_mc_limited: bool
    veto: dict
    notes: dict = field(default_factory=dict)

    def yields(self, scenario):
        """Frozen yield list [B0, Bs, total Z, pi0pi0] for a scenario."""
        y = [self.signal[SIGNALS[0]]["yield"], self.signal[SIGNALS[1]]["yield"], self.z_total,
             self.pi0pi0["yield"]]
        if scenario != "none":
            y[0] *= self.veto["bd2gammagamma"]
            y[1] *= self.veto["bs2gammagamma"]
            y[2] *= self.veto["zbb"]
        return y

    def frozen_components(self):
        return [self.signal[SIGNALS[0]]["template"], self.signal[SIGNALS[1]]["template"],
                self.z_combined, self.pi0pi0["template"]]


def reconstruct_point(frame, meta, ref, design, cut, veto, slice_weight=None):
    """Rebuild one frozen working point from the candidate cache without any scan."""
    import limit_reach as lr
    edges = bin_edges()
    mcol = mass_column(design)
    for col in ("score", "event", "mass_nominal", mcol, "truth", "kind", "sample", "file"):
        if col not in frame.columns:
            raise ModelError(f"candidate cache lacks column {col!r}")
    ev = meta["events"]
    nz = ref["n_z"]
    n_b0 = nz * ref["b_zbb"] * ref["two_b"] * ref["f_d"]
    n_bs = nz * ref["b_zbb"] * ref["two_b"] * ref["f_s"]
    gen = {s: int(ev[f"signal|{s}"]) for s in SIGNALS + (PEAK,)}
    n_eff_zbb = ev["zbb_soft|zbb"] + 0.25 * ev["zbb_slice|zbb"]
    w_soft = nz * ref["b_zbb"] / n_eff_zbb
    w_zqq = {s: nz * ref["z_bf"][s] / ev[f"zqq|{s}"] for s in ref["z_bf"] if ev.get(f"zqq|{s}")}
    sig = frame[frame.kind == "signal"]
    z = frame[frame.kind != "signal"].copy()
    if slice_weight is None:
        slice_weight = frozen.FROZEN_SLICE_WEIGHT
    z["w"] = slice_weight * w_soft
    z.loc[z.kind == "zbb_soft", "w"] = w_soft
    for s, w in w_zqq.items():
        z.loc[(z.kind == "zqq") & (z["sample"] == s), "w"] = w
    signal = {}
    for s in SIGNALS:
        g = sig[(sig["sample"] == s) & (sig.truth == 1) & (sig.score > cut)]
        inr = g[(g[mcol] > frozen.RANGE[0]) & (g[mcol] < frozen.RANGE[1])]
        ngroups = inr.groupby(["file", "event"]).ngroups
        eff = ngroups / gen[s]
        tpl, shape = frozen.dscb_template(inr[mcol].to_numpy(), edges)     # native dtype
        signal[s] = {"eff": eff, "rows": int(len(inr)), "unique_events": int(ngroups), "dtype": str(inr[mcol].dtype),
                     "shape": {k: (int(v) if k == "n_fit" else (v if k in ("converged", "method") else float(v)))
                               for k, v in shape.items()},
                     "template": tpl,
                     "yield": (n_b0 if s.startswith("bd") else n_bs) * frozen.BF[s] * eff}
    zz = z[z.score > cut]
    zin = zz[(zz.mass_nominal > frozen.RANGE[0]) & (zz.mass_nominal < frozen.RANGE[1])]
    n_raw, n_bkg = int(len(zin)), float(zin.w.sum())
    zl = zin
    bt = np.zeros(len(edges) - 1)
    zinfo = {}
    for fl in FLAVOURS:
        f = zl[zl["sample"] == fl]
        if not len(f):
            continue
        t, slope = frozen.expo_template(f.mass_nominal.to_numpy(), f.w.to_numpy(), edges)
        sumw = float(f.w.sum())
        bt += t * sumw
        mass64 = f.mass_nominal.to_numpy(dtype=float)
        zinfo[fl] = {"slope": slope, "expected": sumw, "raw": int(len(f)),
                     "sum_w2": float(np.sum(f.w.to_numpy() ** 2)), "n_eff": effective_count(f.w.to_numpy()),
                     "slope_sigma": slope_sigma(mass64, f.w.to_numpy(), slope, edges[0], edges[-1]),
                     "raw_by_kind": {k: int(v) for k, v in f.kind.value_counts().items()},
                     "template": t}
    if bt.sum() > 0:
        bt /= bt.sum()
    mc_limited = n_raw < 3
    if mc_limited:
        n_bkg = 2.3 * max([w_soft] + list(w_zqq.values()))
    p = sig[(sig["sample"] == PEAK) & (sig.score > cut)]
    pin = p[(p[mcol] > frozen.RANGE[0]) & (p[mcol] < frozen.RANGE[1])]
    pp_events = int(pin.groupby(["file", "event"]).ngroups)
    n_pk = n_b0 * ref["bpi"] * pp_events / gen[PEAK]
    pp_tpl = lr.smooth_template(pin[mcol].to_numpy(), edges) if len(pin) else np.zeros(len(edges) - 1)
    return Point(design=design, cut=float(cut), edges=edges,
                 production={"n_B0": n_b0, "n_Bs": n_bs, "bf": dict(frozen.BF), "bpi": ref["bpi"]},
                 generated=gen, signal=signal,
                 pi0pi0={"template": pp_tpl, "rows": int(len(pin)), "unique_events": pp_events, "yield": n_pk,
                         "generated": gen[PEAK], "efficiency": pp_events / gen[PEAK]},
                 z=zinfo, z_combined=bt, z_total=n_bkg, z_raw_total=n_raw, z_mc_limited=mc_limited,
                 veto=veto, notes={"weights": {"zbb_soft": w_soft, "zbb_slice": slice_weight * w_soft, **w_zqq}})


# ----------------------------------------------------------------------------- likelihood model
@dataclass
class ModelInputs:
    edges: np.ndarray
    shapes: dict            # {"B0": shape, "Bs": shape} DSCB parameters (mu, sigma, alpha_l, n_l, alpha_r, n_r)
    signal_yield: dict      # {"B0": S_d, "Bs": S_s} at the scenario
    pi0pi0_template: np.ndarray
    pi0pi0_yield: float
    z: dict                 # flavour -> {"slope", "yield", "n_eff", "slope_sigma"}
    pi0pi0_mc_rel: float = None
    z_weights: dict = field(default_factory=lambda: {"up": 0.116 / 0.272, "down": 0.156 / 0.272})


@dataclass
class PriorConfig:
    rel_B_Zbb: float = 0.
    rel_f_d: float = 0.
    rel_f_s: float = 0.
    corr_f_d_f_s: float = 0.
    rel_B_Zcc: float = 0.
    rel_B_down: float = 0.
    rel_B_up: float = 0.
    rel_pi0pi0_bf: float = None
    response_mass_sigma: float = None       # None: flat (unconstrained) common mass scale
    response_resolution_sigma: float = None
    min_effective_count: float = 5.0


def priors_from_reference(ref, response_mass_sigma=None, response_resolution_sigma=None, min_effective_count=5.0):
    p = ref["priors_rel"]
    return PriorConfig(rel_B_Zbb=p["B_Zbb"], rel_f_d=p["f_d"], rel_f_s=p["f_s"],
                       corr_f_d_f_s=ref["corr_f_d_f_s"], rel_B_Zcc=p["B_Zcc"], rel_B_down=p["B_down"],
                       rel_B_up=p["B_up"], rel_pi0pi0_bf=p["pi0pi0_bf"],
                       response_mass_sigma=response_mass_sigma,
                       response_resolution_sigma=response_resolution_sigma,
                       min_effective_count=min_effective_count)


@dataclass
class ModelConfig:
    groups: tuple = ()
    z_total: str = "free"
    priors: PriorConfig = field(default_factory=PriorConfig)
    name: str = "custom"


@dataclass
class FitResult:
    phi: np.ndarray
    objective: float
    converged: bool
    status: str
    n_iter: int
    decrement: float
    at_bound: tuple = ()
    n_singular: int = 0


def inv_psd(h, rel_cut=1.e-13):
    """Inverse of a symmetric positive (semi)definite matrix with Jacobi equilibration.

    Returns (inverse, info); directions below ``rel_cut`` of the largest equilibrated eigenvalue are
    dropped (pseudo-inverse) and counted in ``n_singular``.
    """
    d = np.sqrt(np.maximum(np.diag(h), 1.e-300))
    hs = h / np.outer(d, d)
    w, v = np.linalg.eigh(0.5 * (hs + hs.T))
    keep = w > rel_cut * w.max()
    inv_s = (v[:, keep] / w[keep]) @ v[:, keep].T
    info = {"min_eigenvalue": float(w.min()), "max_eigenvalue": float(w.max()),
            "condition": float(w.max() / w[keep].min()) if keep.any() else math.inf,
            "n_singular": int((~keep).sum())}
    return inv_s / np.outer(d, d), info


class Model:
    """Binned Poisson likelihood; parameters present are fixed by ``ModelConfig`` (see module doc)."""

    def __init__(self, inputs, config):
        self.inputs = inputs
        self.config = config
        self.edges = np.asarray(inputs.edges, dtype=float)
        self.nb = len(self.edges) - 1
        self.flavours = tuple(f for f in FLAVOURS if f in inputs.z)
        if config.z_total not in ("free", "constrained"):
            raise ModelError("z_total must be 'free' or 'constrained'")
        unknown = set(config.groups) - set(GROUPS)
        if unknown:
            raise ModelError(f"unknown nuisance groups {sorted(unknown)}")
        self._build_parameters()
        self.T_B0 = dscb_bins(self.edges, inputs.shapes["B0"])
        self.T_Bs = dscb_bins(self.edges, inputs.shapes["Bs"])
        self.T_z = {f: expo_bins(self.edges, inputs.z[f]["slope"]) for f in self.flavours}
        self.response = "s_mass" in self.pos or "s_res" in self.pos

    # -- parameters and priors
    def _build_parameters(self):
        cfg, pri, inp = self.config, self.config.priors, self.inputs
        groups = set(cfg.groups)
        specs, dropped, self.notes = [], [], {}

        def add(name, nominal, lower, upper, sigma):
            specs.append((name, nominal, lower, upper, sigma))

        def prior_sigma(name, rel, allow_flat=False):
            if rel is None:
                dropped.append((name, "no uncertainty available in the inputs"))
                return False
            rel = float(rel)
            if not math.isfinite(rel) or rel < 0:
                raise ModelError(f"{name}: prior width must be finite and non-negative, got {rel}")
            if rel == 0.0:
                dropped.append((name, "zero uncertainty: parameter fixed"))
                return False
            return True

        add("mu_B0", 1.0, 0.0, 1.e3, None)
        add("mu_Bs", 1.0, 0.0, 1.e3, None)
        if cfg.z_total == "free":
            add("ln_Z_total", 0.0, -30., 30., None)
        if "production" in groups:
            for name, rel in (("x_B_Zbb", pri.rel_B_Zbb), ("x_f_d", pri.rel_f_d), ("x_f_s", pri.rel_f_s)):
                if prior_sigma(name, rel):
                    add(name, 0.0, -30., 30., float(rel))
        if "z_fractions" in groups:
            wanted = (("x_B_Zcc", pri.rel_B_Zcc, "zcc" in self.flavours),
                      ("x_B_down", pri.rel_B_down, "zss" in self.flavours or "zud" in self.flavours),
                      ("x_B_up", pri.rel_B_up, "zud" in self.flavours))
            for name, rel, needed in wanted:
                if needed and prior_sigma(name, rel):
                    add(name, 0.0, -30., 30., float(rel))
        if "pi0pi0" in groups:
            if prior_sigma("x_pp_bf", pri.rel_pi0pi0_bf):
                add("x_pp_bf", 0.0, -30., 30., float(pri.rel_pi0pi0_bf))
            if prior_sigma("x_pp_mc", inp.pi0pi0_mc_rel):
                add("x_pp_mc", 0.0, -30., 30., float(inp.pi0pi0_mc_rel))
        self.mc_flags = {}
        for f in self.flavours:
            n_eff = inp.z[f].get("n_eff")
            ok = n_eff is not None and n_eff >= pri.min_effective_count and n_eff > 0
            self.mc_flags[f] = {"n_eff": n_eff, "applied": bool(ok and (groups & {"z_mc_yield", "z_mc_shape"}))}
            if not ok:
                if groups & {"z_mc_yield", "z_mc_shape"}:
                    dropped.append((f"mc_{f}", f"n_eff={n_eff} < min_effective_count={pri.min_effective_count}: "
                                    "finite-MC constraint not defensible, frozen composition kept"))
                continue
            if "z_mc_yield" in groups:
                add(f"x_mc_{f}", 0.0, -30., 30., 1.0 / math.sqrt(n_eff))
            ss = inp.z[f].get("slope_sigma")
            if "z_mc_shape" in groups:
                if ss is not None and math.isfinite(ss) and ss > 0:
                    k = inp.z[f]["slope"]
                    add(f"dk_{f}", 0.0, -5.0 - k, 20.0 - k, float(ss))
                else:
                    dropped.append((f"dk_{f}", "slope uncertainty unavailable"))
        if "signal_response" in groups:
            for name, sig, lo, hi in (("s_mass", pri.response_mass_sigma, -0.1, 0.1),
                                      ("s_res", pri.response_resolution_sigma, -0.9, 3.0)):
                if sig is not None and prior_sigma(name, sig):
                    add(name, 0.0, lo, hi, float(sig))
                elif sig is None:
                    add(name, 0.0, lo, hi, None)         # flat: identified by the data alone
        order = {n: i for i, n in enumerate(ALL_PARAMS)}
        specs.sort(key=lambda s: order[s[0]])
        self.names = tuple(s[0] for s in specs)
        self.pos = {n: i for i, n in enumerate(self.names)}
        self.npar = len(specs)
        self.x0 = np.array([s[1] for s in specs], dtype=float)
        self.lower = np.array([s[2] for s in specs], dtype=float)
        self.upper = np.array([s[3] for s in specs], dtype=float)
        self.sigma = {s[0]: s[4] for s in specs}
        self.dropped = dropped
        q = np.zeros((self.npar, self.npar))
        self.cov_blocks = []                       # (indices, covariance) of every Gaussian block
        pair = ("x_f_d", "x_f_s")
        rho = float(pri.corr_f_d_f_s)
        if pair[0] in self.pos and pair[1] in self.pos:
            if not (math.isfinite(rho) and -1.0 < rho < 1.0):
                raise ModelError(f"corr(f_d,f_s) must be in (-1,1) for a positive-definite prior, got {rho}")
            idx = [self.pos[pair[0]], self.pos[pair[1]]]
            sd, ss_ = self.sigma[pair[0]], self.sigma[pair[1]]
            c = np.array([[sd * sd, rho * sd * ss_], [rho * sd * ss_, ss_ * ss_]])
            q[np.ix_(idx, idx)] = np.linalg.inv(c)
            self.cov_blocks.append((idx, c))
            singles = [n for n in self.names if self.sigma[n] is not None and n not in pair]
        else:
            singles = [n for n in self.names if self.sigma[n] is not None]
        for n in singles:
            j = self.pos[n]
            q[j, j] = 1.0 / self.sigma[n] ** 2
            self.cov_blocks.append(([j], np.array([[self.sigma[n] ** 2]])))
        self.Q = q

    # -- expectation and its Jacobian
    def expectation(self, phi, jac=True):
        pos, inp, edges = self.pos, self.inputs, self.edges

        def g(name):
            j = pos.get(name)
            return 0.0 if j is None else phi[j]

        x_b, x_fd, x_fs = g("x_B_Zbb"), g("x_f_d"), g("x_f_s")
        mu_d, mu_s = phi[pos["mu_B0"]], phi[pos["mu_Bs"]]
        J = np.zeros((self.nb, self.npar)) if jac else None

        def put(name, vec):
            if jac and name in pos:
                J[:, pos[name]] += vec

        shape_d, shape_s = inp.shapes["B0"], inp.shapes["Bs"]
        if self.response:
            sm, sr = g("s_mass"), g("s_res")
            res_d = dscb_bins(edges, shape_d, shape_d["mu"] * (1 + sm), shape_d["sigma"] * (1 + sr), jac)
            res_s = dscb_bins(edges, shape_s, shape_s["mu"] * (1 + sm), shape_s["sigma"] * (1 + sr), jac)
            T_d, T_s = (res_d[0], res_s[0]) if jac else (res_d, res_s)
        else:
            T_d, T_s = self.T_B0, self.T_Bs
        a_d = inp.signal_yield["B0"] * math.exp(x_b + x_fd)
        a_s = inp.signal_yield["Bs"] * math.exp(x_b + x_fs)
        nu_d, nu_s = a_d * mu_d, a_s * mu_s
        total = nu_d * T_d + nu_s * T_s
        if jac:
            J[:, pos["mu_B0"]] += a_d * T_d
            J[:, pos["mu_Bs"]] += a_s * T_s
            vd, vs = nu_d * T_d, nu_s * T_s
            put("x_B_Zbb", vd + vs)
            put("x_f_d", vd)
            put("x_f_s", vs)
            if self.response:
                put("s_mass", nu_d * res_d[1] * shape_d["mu"] + nu_s * res_s[1] * shape_s["mu"])
                put("s_res", nu_d * res_d[2] * shape_d["sigma"] + nu_s * res_s[2] * shape_s["sigma"])
        ez = math.exp(g("ln_Z_total"))
        w_up, w_dn = inp.z_weights["up"], inp.z_weights["down"]
        x_up, x_dn = g("x_B_up"), g("x_B_down")
        for f in self.flavours:
            info = inp.z[f]
            dk_name = f"dk_{f}"
            if dk_name in pos:
                T, dT = expo_bins(edges, info["slope"] + phi[pos[dk_name]], True)
            else:
                T, dT = self.T_z[f], None
            e_mc = math.exp(g(f"x_mc_{f}"))
            if f == "zbb":
                mult = math.exp(x_b) * e_mc
            elif f == "zcc":
                mult = math.exp(g("x_B_Zcc")) * e_mc
            elif f == "zss":
                mult = math.exp(x_dn) * e_mc
            else:
                mix = w_up * math.exp(x_up) + w_dn * math.exp(x_dn)
                mult = mix * e_mc
            nu = ez * info["yield"] * mult
            v = nu * T
            total = total + v
            if jac:
                put("ln_Z_total", v)
                put(f"x_mc_{f}", v)
                if f == "zbb":
                    put("x_B_Zbb", v)
                elif f == "zcc":
                    put("x_B_Zcc", v)
                elif f == "zss":
                    put("x_B_down", v)
                else:
                    put("x_B_up", v * (w_up * math.exp(x_up) / mix))
                    put("x_B_down", v * (w_dn * math.exp(x_dn) / mix))
                if dT is not None:
                    put(dk_name, nu * dT)
        nu_pp = inp.pi0pi0_yield * math.exp(g("x_pp_bf") + g("x_pp_mc") + x_b + x_fd)
        v = nu_pp * inp.pi0pi0_template
        total = total + v
        if jac:
            for name in ("x_pp_bf", "x_pp_mc", "x_B_Zbb", "x_f_d"):
                put(name, v)
        return total, J

    # -- objective: Poisson deviance (mu - n + n ln n/mu) plus Gaussian priors
    def objective(self, phi, n, centers=None):
        mu, _ = self.expectation(phi, jac=False)
        if not (np.all(np.isfinite(mu)) and np.all(mu > 0)):
            raise FloatingPointError("non-positive or non-finite bin expectation")
        pos = n > 0
        dev = mu - n
        dev[pos] += n[pos] * np.log(n[pos] / mu[pos])
        d = phi - (self.x0 if centers is None else centers)
        return float(dev.sum() + 0.5 * d @ self.Q @ d)

    def evaluate(self, phi, n, centers=None):
        mu, J = self.expectation(phi, jac=True)
        if not (np.all(np.isfinite(mu)) and np.all(mu > 0)):
            raise FloatingPointError("non-positive or non-finite bin expectation")
        ratio = n / mu
        pos = n > 0
        dev = mu - n
        dev[pos] += n[pos] * np.log(ratio[pos])
        d = phi - (self.x0 if centers is None else centers)
        qd = self.Q @ d
        f = float(dev.sum() + 0.5 * d @ qd)
        grad = J.T @ (1.0 - ratio) + qd
        info = J.T @ (J / mu[:, None]) + self.Q
        return f, grad, info

    def information(self, phi):
        mu, J = self.expectation(phi, jac=True)
        return J.T @ (J / mu[:, None]) + self.Q

    def asimov_phi(self, **overrides):
        phi = self.x0.copy()
        for k, v in overrides.items():
            phi[self.pos[k]] = v
        return phi

    def flavour_yields(self, phi):
        """Expected yield of every Z flavour at ``phi`` (same multipliers as ``expectation``)."""
        pos, inp = self.pos, self.inputs

        def g(name):
            j = pos.get(name)
            return 0.0 if j is None else phi[j]

        ez, x_b, x_up, x_dn = math.exp(g("ln_Z_total")), g("x_B_Zbb"), g("x_B_up"), g("x_B_down")
        out = {}
        for f in self.flavours:
            e_mc = math.exp(g(f"x_mc_{f}"))
            if f == "zbb":
                mult = math.exp(x_b) * e_mc
            elif f == "zcc":
                mult = math.exp(g("x_B_Zcc")) * e_mc
            elif f == "zss":
                mult = math.exp(x_dn) * e_mc
            else:
                mult = (inp.z_weights["up"] * math.exp(x_up) + inp.z_weights["down"] * math.exp(x_dn)) * e_mc
            out[f] = ez * inp.z[f]["yield"] * mult
        return out

    def z_total_yield(self, phi):
        return float(sum(self.flavour_yields(phi).values()))

    # -- Levenberg-Marquardt (Fisher-scoring model) minimiser with box bounds
    def fit(self, n, centers=None, fixed=None, start=None, maxiter=300, tol=1.e-7, trace=None):
        """Minimise deviance + priors.  Gauss-Newton model with the expected information, Nielsen damping.

        Converged when the Newton decrement g^T H^-1 g < 2 tol (expected remaining decrease < tol in NLL).
        ``converged_loose`` (decrement < 1e-3 at the iteration or damping limit) is usable but reported as such.
        """
        n = np.asarray(n, dtype=float)
        centers = self.x0 if centers is None else np.asarray(centers, dtype=float)
        phi = (self.x0 if start is None else np.asarray(start, dtype=float)).copy()
        free = np.ones(self.npar, bool)
        for name, value in (fixed or {}).items():
            j = self.pos[name]
            if not (self.lower[j] <= value <= self.upper[j]):
                raise ModelError(f"fixed value {name}={value} outside its bounds")
            phi[j], free[j] = value, False
        phi = np.clip(phi, self.lower, self.upper)
        try:
            f, grad, info = self.evaluate(phi, n, centers)
        except FloatingPointError:
            return FitResult(phi, math.inf, False, "non_finite_start", 0, math.inf)
        status, decrement, n_sing, lam, nu, it = "max_iterations", math.inf, 0, 1.e-3, 2.0, 0
        for it in range(1, maxiter + 1):
            hold = ((phi <= self.lower + 1.e-12) & (grad > 0)) | ((phi >= self.upper - 1.e-12) & (grad < 0))
            act = free & ~hold
            if not act.any():
                status, decrement = "converged", 0.0
                break
            ha = info[np.ix_(act, act)]
            d = np.sqrt(np.maximum(np.diag(ha), 1.e-300))
            hs = ha / np.outer(d, d)
            gs = grad[act] / d
            w, v = np.linalg.eigh(0.5 * (hs + hs.T))
            keep = w > 1.e-13 * w.max()
            n_sing = int((~keep).sum())
            wk, vk = w[keep], v[:, keep]
            vg = vk.T @ gs
            decrement = float(np.sum(vg * vg / wk))
            if trace is not None:
                trace.append({"iteration": it, "objective": f, "decrement": decrement, "damping": lam,
                              "n_singular": n_sing, "n_active": int(act.sum())})
            if decrement < 2.0 * tol:
                status = "converged"
                break
            accepted = False
            for _ in range(40):
                step_s = -(vk @ (vg / (wk + lam)))
                trial = phi.copy()
                trial[act] += step_s / d
                trial = np.clip(trial, self.lower, self.upper)
                try:
                    ft = self.objective(trial, n, centers)
                except FloatingPointError:
                    ft = math.inf
                pred = -(gs @ step_s + 0.5 * step_s @ hs @ step_s)
                actual = f - ft
                if math.isfinite(ft) and actual > 1.e-4 * max(pred, 0.0) - 1.e-10:
                    rho = actual / pred if pred > 0 else 1.0
                    lam *= max(1.0 / 3.0, 1.0 - (2.0 * rho - 1.0) ** 3)
                    lam, nu, accepted = max(lam, 1.e-12), 2.0, True
                    break
                lam *= nu
                nu *= 2.0
            if not accepted:
                status = "converged_loose" if decrement < 1.e-3 else "damping_failed"
                break
            phi = trial
            f, grad, info = self.evaluate(phi, n, centers)
        if status == "max_iterations" and decrement < 1.e-3:
            status = "converged_loose"
        converged = status in ("converged", "converged_loose")
        at_bound = tuple(self.names[j] for j in range(self.npar)
                         if free[j] and (phi[j] <= self.lower[j] + 1.e-12 or phi[j] >= self.upper[j] - 1.e-12))
        return FitResult(phi, f, converged, status, it, decrement, at_bound, n_sing)

    def draw_centers(self, z_by_name):
        """Auxiliary measurements ~ N(nominal, prior covariance) from standard normals indexed by name."""
        centers = self.x0.copy()
        for idx, c in self.cov_blocks:
            z = np.array([z_by_name[self.names[j]] for j in idx])
            centers[idx] = self.x0[idx] + np.linalg.cholesky(c) @ z
        return centers


# ----------------------------------------------------------------------------- statistics
def strength_covariance(cov, pos, yields=None):
    i, j = pos["mu_B0"], pos["mu_Bs"]
    c = np.array([[cov[i, i], cov[i, j]], [cov[j, i], cov[j, j]]])
    s = np.sqrt(np.diag(c))
    out = {"parameters": ["mu_B0", "mu_Bs"], "matrix": c.tolist(), "sigma": s.tolist(),
           "correlation": float(c[0, 1] / (s[0] * s[1])),
           "sigma_log_Bs_over_B0": math.sqrt(max(c[0, 0] + c[1, 1] - 2 * c[0, 1], 0.0)),
           "note": "relative to the SM-normalised Asimov point (mu = 1): relative covariance of the "
                   "BF/BF_SM strengths; sigma_log_Bs_over_B0 is the first-order error of ln(mu_Bs/mu_B0)"}
    if yields is not None:
        sc = np.array([yields["B0"], yields["Bs"]])
        out["matrix_events"] = (c * np.outer(sc, sc)).tolist()
    return out


def fisher_ul(model, scenario_yield_b0):
    """Frozen UL convention at the B0 = 0 Asimov point (other components nominal)."""
    phi = model.asimov_phi(mu_B0=0.0)
    cov, _ = inv_psd(model.information(phi))
    sig = math.sqrt(cov[model.pos["mu_B0"], model.pos["mu_B0"]])
    raw = UL_SIGMA * sig * scenario_yield_b0
    events = max(raw, UL_FLOOR_EVENTS)
    return {"events": events, "unfloored_events": raw, "floor_applied": raw < UL_FLOOR_EVENTS,
            "bf": events / max(scenario_yield_b0 / frozen.BF["bd2gammagamma"], 1.e-30),
            "sigma_events": sig * scenario_yield_b0,
            "convention": "max(1.96 sigma(B0|B0=0 Asimov, expected information), 3 events); Asimov "
                          "expectation, not an observed limit"}


def profile_scan_root(model, n, poi, target, centers, start, upper_start, f_min, lo=0.0):
    """Smallest/largest strength where 2(F_prof - F_min) crosses ``target`` (brentq on warm-started fits)."""
    from scipy.optimize import brentq
    state = {"phi": start.copy(), "ok": True}

    def g(x):
        r = model.fit(n, centers, fixed={poi: float(x)}, start=state["phi"])
        state["ok"] &= r.converged
        state["phi"] = r.phi
        return 2.0 * (r.objective - f_min) - target
    hi = upper_start
    for _ in range(40):
        if g(hi) > 0:
            break
        hi *= 2.0
    else:
        return None, False
    return brentq(g, lo, hi, xtol=1.e-9, rtol=1.e-10), state["ok"]


def profile_ul(model, yield_b0):
    """Profile-likelihood expected UL (q_mu = 1.96^2 on the B0-absent Asimov data), same floor."""
    phi_b = model.asimov_phi(mu_B0=0.0)
    n = model.expectation(phi_b, jac=False)[0]
    f_min = model.objective(phi_b, n)
    cov, _ = inv_psd(model.information(phi_b))
    s0 = math.sqrt(cov[model.pos["mu_B0"], model.pos["mu_B0"]])
    root, ok = profile_scan_root(model, n, "mu_B0", UL_SIGMA ** 2, None, phi_b, max(UL_SIGMA * s0, 1.e-6),
                                 f_min)
    if root is None:
        return {"events": None, "bf": None, "converged": False, "convention": "profile root not bracketed"}
    events = max(root * yield_b0, UL_FLOOR_EVENTS)
    return {"events": events, "unfloored_events": root * yield_b0, "floor_applied": root * yield_b0 < UL_FLOOR_EVENTS,
            "bf": events / max(yield_b0 / frozen.BF["bd2gammagamma"], 1.e-30), "converged": bool(ok),
            "convention": "q_mu = 1.96^2 profile-likelihood crossing on the B0-absent Asimov data, same 3-event "
                          "floor; production priors act at mu > 0"}


def profile_interval(model, n, poi, res_hat, sigma_hat, centers=None, q=1.0):
    """68.27% (q=1) profile-likelihood interval of one strength around the global fit."""
    j = model.pos[poi]
    mu_hat = res_hat.phi[j]
    f_min = res_hat.objective
    step = max(float(sigma_hat), 1.e-6)
    up, ok_up = profile_scan_root(model, n, poi, q, centers, res_hat.phi, mu_hat + step, f_min, lo=mu_hat)
    out = {"mu_hat": float(mu_hat), "upper": up, "q": q, "converged": bool(ok_up and up is not None)}
    f0 = model.fit(n, centers, fixed={poi: 0.0}, start=res_hat.phi)
    if mu_hat <= 0.0 or 2.0 * (f0.objective - f_min) < q:
        out["lower"], out["lower_at_boundary"] = 0.0, True
    else:
        from scipy.optimize import brentq
        state = {"phi": res_hat.phi.copy(), "ok": True}

        def g(x):
            r = model.fit(n, centers, fixed={poi: float(x)}, start=state["phi"])
            state["ok"] &= r.converged
            state["phi"] = r.phi
            return 2.0 * (r.objective - f_min) - q
        out["lower"] = float(brentq(g, 0.0, mu_hat, xtol=1.e-9, rtol=1.e-10))
        out["lower_at_boundary"] = False
        out["converged"] = bool(out["converged"] and state["ok"])
    out["convention"] = "profile likelihood, 2 Delta NLL = 1 (nominal auxiliary measurements), floor at mu = 0"
    return out


def pull_table(model, phi, centers=None, threshold=2.0):
    """Nuisance values in units of their prior width (only parameters that carry a prior)."""
    centers = model.x0 if centers is None else centers
    rows = []
    for j, name in enumerate(model.names):
        sg = model.sigma[name]
        if sg:
            pull = float((phi[j] - centers[j]) / sg)
            if abs(pull) >= threshold:
                rows.append({"name": name, "value": float(phi[j]), "pull_in_prior_sigma": pull})
    return sorted(rows, key=lambda r: -abs(r["pull_in_prior_sigma"]))


def null_fit_report(model, r, other_poi):
    pulls = pull_table(model, r.phi)
    top = max((abs(p["pull_in_prior_sigma"]) for p in pulls), default=0.0)
    return {"converged": r.converged, "status": r.status, "iterations": r.n_iter,
            "objective": r.objective, f"fitted_{other_poi}": float(r.phi[model.pos[other_poi]]),
            "nuisances_beyond_2_prior_sigma": pulls[:6], "max_abs_pull": top,
            "prior_tail_limited": bool(top > 3.0)}


def asimov_summary(model, yields, profile_intervals=True, profile_ul_fit=True):
    """Significance, covariance, precision and expected-UL conventions of one named likelihood."""
    phi0 = model.asimov_phi()
    n = model.expectation(phi0, jac=False)[0]
    f_hat = model.objective(phi0, n)
    h = model.information(phi0)
    cov, hinfo = inv_psd(h)
    pos = model.pos
    out = {"name": model.config.name, "groups": list(model.config.groups), "z_total": model.config.z_total,
           "n_parameters": model.npar, "free_parameters": list(model.names),
           "asimov_objective_at_nominal": f_hat}
    z, conv, null = {}, {}, {}
    for key, poi, other in (("B0", "mu_B0", "mu_Bs"), ("Bs", "mu_Bs", "mu_B0")):
        r = model.fit(n, fixed={poi: 0.0}, start=model.asimov_phi(**{poi: 0.0}))
        z[key] = math.sqrt(max(2.0 * (r.objective - f_hat), 0.0))
        conv[key] = r.converged
        null[key] = null_fit_report(model, r, other)
    out["Z_B0"], out["Z_Bs"], out["profile_converged"] = z["B0"], z["Bs"], conv
    out["null_fits"] = null
    sig = {"B0": math.sqrt(cov[pos["mu_B0"], pos["mu_B0"]]) * yields["B0"],
           "Bs": math.sqrt(cov[pos["mu_Bs"], pos["mu_Bs"]]) * yields["Bs"]}
    if model.flavours:
        eps = 1.e-6
        grad = np.zeros(model.npar)
        for j in range(model.npar):
            hi_, lo_ = phi0.copy(), phi0.copy()
            hi_[j] += eps
            lo_[j] -= eps
            grad[j] = (model.z_total_yield(hi_) - model.z_total_yield(lo_)) / (2 * eps)
        sig["Z_total"] = math.sqrt(max(float(grad @ cov @ grad), 0.0))
    out["sigma_N"] = sig
    out["rel_precision"] = {"B0": sig["B0"] / max(yields["B0"], 1.e-30), "Bs": sig["Bs"] / max(yields["Bs"], 1.e-30)}
    out["signal_strength_covariance"] = strength_covariance(cov, pos, yields)
    out["signal_strength_covariance"]["production_group_included"] = "x_f_s" in pos
    out["bf_precision_abs"] = {"B0": out["rel_precision"]["B0"] * frozen.BF["bd2gammagamma"],
                               "Bs": out["rel_precision"]["Bs"] * frozen.BF["bs2gammagamma"]}
    out["information"] = hinfo
    out["expected_ul_B0"] = {"fisher": fisher_ul(model, yields["B0"])}
    if profile_ul_fit:
        out["expected_ul_B0"]["profile"] = profile_ul(model, yields["B0"])
    diag = []
    for name in model.names:
        if name in POIS:
            continue
        j = pos[name]
        post = math.sqrt(cov[j, j])
        sg = model.sigma[name]
        entry = {"name": name, "group": PARAM_GROUP[name], "prior_sigma": sg, "posterior_sigma": post,
                 "constraint_ratio": (post / sg) if sg else None,
                 "corr_mu_B0": float(cov[j, pos["mu_B0"]] / (post * math.sqrt(cov[pos["mu_B0"], pos["mu_B0"]]))),
                 "corr_mu_Bs": float(cov[j, pos["mu_Bs"]] / (post * math.sqrt(cov[pos["mu_Bs"], pos["mu_Bs"]])))}
        entry["data_constrained"] = bool(sg is None or entry["constraint_ratio"] < 0.95)
        diag.append(entry)
    out["nuisance_diagnostics"] = diag
    out["dropped_parameters"] = [{"name": a, "reason": b} for a, b in model.dropped]
    out["finite_mc"] = model.mc_flags
    if profile_intervals:
        r_hat = model.fit(n, start=phi0)
        out["profile_interval_68"] = {
            key: profile_interval(model, n, poi, r_hat, math.sqrt(cov[pos[poi], pos[poi]]))
            for key, poi in (("B0", "mu_B0"), ("Bs", "mu_Bs"))}
    return out


def fit_summary(model, n):
    """Global fit and q0-style significance of any (possibly stressed) data vector."""
    r = model.fit(n, start=model.x0)
    out = {"converged": r.converged, "status": r.status, "objective": r.objective,
           "mu_B0": float(r.phi[model.pos["mu_B0"]]), "mu_Bs": float(r.phi[model.pos["mu_Bs"]])}
    for key, poi in (("B0", "mu_B0"), ("Bs", "mu_Bs")):
        r0 = model.fit(n, fixed={poi: 0.0}, start=r.phi)
        out[f"Z_{key}"] = math.sqrt(max(2.0 * (r0.objective - r.objective), 0.0))
        out[f"profile_converged_{key}"] = r0.converged
    for name in ("s_mass", "s_res"):
        if name in model.pos:
            out[name] = float(r.phi[model.pos[name]])
    return out


def stress_scenarios(baseline, constrained, specs):
    """Hypothesis-only common signal-shape stress: the DATA carry the shift, the models do not know it."""
    if "s_mass" not in constrained.pos or "s_res" not in constrained.pos:
        return {"skipped": "response parameters absent from the constrained model"}
    rows = []
    for name, d_mass, res_scale in specs:
        phi = constrained.asimov_phi(s_mass=d_mass, s_res=res_scale - 1.0)
        n = constrained.expectation(phi, jac=False)[0]
        rows.append({"name": name, "mass_scale_shift_rel": d_mass, "resolution_scale": res_scale,
                     "mass_shift_mev_B0": 1000. * d_mass * constrained.inputs.shapes["B0"]["mu"],
                     "mass_shift_mev_Bs": 1000. * d_mass * constrained.inputs.shapes["Bs"]["mu"],
                     "frozen_baseline_nominal_templates": fit_summary(baseline, n),
                     "e5_constrained_with_response_nuisances": fit_summary(constrained, n)})
    return {"status": "hypothesis_only", "rows": rows,
            "note": "Asimov data built with the stressed common response; models fit nominal templates (baseline) "
                    "or float the common mass/resolution scale. Magnitudes are explicit hypotheses, not calibrations."}


# ----------------------------------------------------------------------------- closure
def model_inputs(point, scenario, ref):
    y = point.yields(scenario)
    veto_z = 1.0 if scenario == "none" else point.veto["zbb"]
    pp_mc = None
    if point.pi0pi0["unique_events"] > 0:
        eff = point.pi0pi0["efficiency"]
        pp_mc = math.sqrt((1.0 - eff) / point.pi0pi0["unique_events"])
    if point.z_mc_limited:
        raise ModelError("frozen Z yield is an MC-limited upper bound: no flavour decomposition is defined")
    return ModelInputs(
        edges=point.edges,
        shapes={"B0": point.signal[SIGNALS[0]]["shape"], "Bs": point.signal[SIGNALS[1]]["shape"]},
        signal_yield={"B0": y[0], "Bs": y[1]}, pi0pi0_template=point.pi0pi0["template"], pi0pi0_yield=y[3],
        pi0pi0_mc_rel=pp_mc,
        z={f: {"slope": d["slope"], "yield": d["expected"] * veto_z, "n_eff": d["n_eff"],
               "slope_sigma": d["slope_sigma"]} for f, d in point.z.items()},
        z_weights=ref["z_up_down_weights"])


def _cmp(rows, name, value, reference, rtol=0.0, atol=0.0):
    value, reference = float(value), float(reference)
    diff = abs(value - reference)
    scale = max(abs(reference), 1.e-300)
    rows.append({"metric": name, "value": value, "reference": reference, "abs_diff": diff,
                 "rel_diff": diff / scale, "rtol": rtol, "atol": atol,
                 "passed": bool(diff <= atol + rtol * abs(reference))})


def closure_report(point, frozen_doc, ref):
    """Compare the reconstruction, the frozen estimator and the engine (nuisances off) with the frozen JSON."""
    row = frozen_doc["designs"][point.design]["cuts"][repr(point.cut)]
    info = row["info"]
    t = CLOSURE_TOL
    rows = []
    for s in SIGNALS:
        sig, fj = point.signal[s], info[s]
        _cmp(rows, f"{s}.eff", sig["eff"], fj["eff"], **t["efficiency"])
        _cmp(rows, f"{s}.n_fit", sig["shape"]["n_fit"], fj["n_fit"])
        _cmp(rows, f"{s}.sigma_mev", 1000 * sig["shape"]["sigma"], fj["sigma_mev"], **t["dscb"])
        _cmp(rows, f"{s}.mu_gev", sig["shape"]["mu"], fj["mu_gev"], **t["dscb"])
        rebuilt = dscb_bins(point.edges, sig["shape"])
        _cmp(rows, f"{s}.template_rebuild_max_abs", np.max(np.abs(rebuilt - sig["template"])), 0.0, **t["template"])
    z = info["zbb"]
    for fl in FLAVOURS:
        if fl in z["raw_by_flavour"]:
            if fl not in point.z:
                rows.append({"metric": f"zbb.{fl}.present", "value": 0, "reference": 1, "passed": False})
                continue
            d = point.z[fl]
            _cmp(rows, f"zbb.{fl}.raw", d["raw"], z["raw_by_flavour"][fl])
            _cmp(rows, f"zbb.{fl}.expected", d["expected"], z["expected_by_flavour"][fl], **t["yield"])
            _cmp(rows, f"zbb.{fl}.slope", d["slope"], z["slope"][fl], **t["slope"])
    _cmp(rows, "zbb.raw_total", point.z_raw_total, z["raw"])
    _cmp(rows, "zbb.expected_total", point.z_total, z["expected"], **t["yield"])
    rows.append({"metric": "zbb.mc_limited", "value": point.z_mc_limited, "reference": z["mc_limited"],
                 "passed": bool(point.z_mc_limited == z["mc_limited"])})
    _cmp(rows, "pi0pi0.raw_rows", point.pi0pi0["rows"], info["pi0pi0"]["raw"])
    _cmp(rows, "pi0pi0.expected", point.pi0pi0["yield"], info["pi0pi0"]["expected"], **t["yield"])
    results = {}
    for scen in SCENARIOS:
        fj = row[scen]
        y = point.yields(scen)
        for key, val in zip(("B0", "Bs", "zbb", "pi0pi0"), y):
            _cmp(rows, f"{scen}.yield.{key}", val, fj["yields"][key], **t["yield"])
        o = frozen.asimov(point.frozen_components(), y)
        ul_bf = o["ul_events_B0"] / max(y[0] / frozen.BF["bd2gammagamma"], 1.e-30)
        for key in ("Z_B0", "Z_Bs"):
            _cmp(rows, f"{scen}.reference_estimator.{key}", o[key], fj[key], **t["z_reference_estimator"])
        for key in ("B0", "Bs", "bkg"):
            _cmp(rows, f"{scen}.reference_estimator.sigma_N.{key}", o["sigma_N"][key], fj["sigma_N"][key], **t["fisher"])
        _cmp(rows, f"{scen}.reference_estimator.ul_events_B0", o["ul_events_B0"], fj["ul_events_B0"], **t["fisher"])
        _cmp(rows, f"{scen}.reference_estimator.ul_bf_B0", ul_bf, fj["ul_bf_B0"], **t["fisher"])
        base = Model(model_inputs(point, scen, ref), ModelConfig(groups=(), z_total="free", name="frozen_baseline"))
        phi0 = base.asimov_phi()
        n = base.expectation(phi0, jac=False)[0]
        cov, _ = inv_psd(base.information(phi0))
        pos = base.pos
        sn = {"B0": math.sqrt(cov[pos["mu_B0"], pos["mu_B0"]]) * y[0],
              "Bs": math.sqrt(cov[pos["mu_Bs"], pos["mu_Bs"]]) * y[1],
              "bkg": math.sqrt(cov[pos["ln_Z_total"], pos["ln_Z_total"]]) * y[2]}
        for key in ("B0", "Bs", "bkg"):
            _cmp(rows, f"{scen}.engine.sigma_N.{key}", sn[key], fj["sigma_N"][key], **t["fisher"])
        _cmp(rows, f"{scen}.engine.rel_prec.B0", sn["B0"] / y[0], fj["rel_prec"]["B0"], **t["fisher"])
        _cmp(rows, f"{scen}.engine.rel_prec.Bs", sn["Bs"] / y[1], fj["rel_prec"]["Bs"], **t["fisher"])
        ul = fisher_ul(base, y[0])
        _cmp(rows, f"{scen}.engine.ul_events_B0", ul["events"], fj["ul_events_B0"], **t["fisher"])
        _cmp(rows, f"{scen}.engine.ul_bf_B0", ul["bf"], fj["ul_bf_B0"], **t["fisher"])
        f_hat = base.objective(phi0, n)
        for key, poi in (("Z_B0", "mu_B0"), ("Z_Bs", "mu_Bs")):
            r = base.fit(n, fixed={poi: 0.0}, start=base.asimov_phi(**{poi: 0.0}))
            _cmp(rows, f"{scen}.engine.{key}", math.sqrt(max(2 * (r.objective - f_hat), 0.0)), fj[key], **t["z_engine"])
            rows.append({"metric": f"{scen}.engine.{key}.fit_converged", "value": r.converged, "reference": True,
                         "passed": bool(r.converged)})
        results[scen] = {"frozen_estimator_Z_B0": o["Z_B0"], "frozen_estimator_Z_Bs": o["Z_Bs"]}
    failed = [r for r in rows if not r["passed"]]
    return {"design": point.design, "cut": point.cut, "passed": not failed, "n_metrics": len(rows),
            "n_failed": len(failed), "tolerances": t,
            "max_rel_diff_numeric": max((r["rel_diff"] for r in rows if "rel_diff" in r and r["reference"] != 0),
                                        default=0.0),
            "metrics": rows, "failed": failed}


def enforce_closure(report):
    if not report["passed"]:
        lines = [f"  {r['metric']}: value={r.get('value')} reference={r.get('reference')} "
                 f"rel_diff={r.get('rel_diff')}" for r in report["failed"][:12]]
        raise ClosureError(f"frozen closure failed for {report['design']} cut {report['cut']} "
                           f"({report['n_failed']}/{report['n_metrics']} metrics):\n" + "\n".join(lines))


# ----------------------------------------------------------------------------- toys
def run_toys(models, n_toys, seed, truth=(1.0, 1.0), aux_modes=("nominal", "fluctuate"), with_q0=False):
    """Deterministic exploratory toys: paired Poisson data, every model fitted to every toy.

    Each toy owns a SeedSequence child, so toy j is identical for any ``n_toys`` and any model/mode set.
    Nuisance truth is nominal; ``nominal`` keeps the auxiliary measurements at their nominal values,
    ``fluctuate`` redraws them from the prior (same standard normals for every model, indexed by name).
    """
    full = max(models.values(), key=lambda m: m.npar)
    phi_true = full.asimov_phi(mu_B0=truth[0], mu_Bs=truth[1])
    mu_true = full.expectation(phi_true, jac=False)[0]
    records = {(name, mode): [] for name in models
               for mode in (aux_modes if len(models[name].cov_blocks) else ("nominal",))}
    for child in np.random.SeedSequence(seed).spawn(n_toys):
        rng = np.random.default_rng(child)
        n = rng.poisson(mu_true).astype(float)
        z = dict(zip(ALL_PARAMS, rng.standard_normal(len(ALL_PARAMS))))
        for (name, mode) in records:
            model = models[name]
            centers = model.draw_centers(z) if mode == "fluctuate" else model.x0
            records[(name, mode)].append(_toy_fit(model, n, centers, truth, with_q0))
    return records


def _toy_fit(model, n, centers, truth, with_q0=False):
    try:
        r = model.fit(n, centers=centers, start=model.x0)
        if not r.converged:
            return {"status": f"fit_not_converged:{r.status}"}
        cov, hinfo = inv_psd(model.information(r.phi))
        if hinfo["n_singular"]:
            return {"status": "information_singular"}
        rec = {"status": "ok", "fit_status": r.status, "iterations": r.n_iter}
        for key, poi, t in (("B0", "mu_B0", truth[0]), ("Bs", "mu_Bs", truth[1])):
            j = model.pos[poi]
            rec[f"mu_{key}"], rec[f"sigma_{key}"] = float(r.phi[j]), math.sqrt(cov[j, j])
            rec[f"boundary_{key}"] = bool(r.phi[j] <= model.lower[j] + 1.e-9)
            if with_q0:
                r0 = model.fit(n, centers=centers, fixed={poi: 0.0}, start=r.phi)
                if not r0.converged:
                    return {"status": f"null_fit_not_converged:{key}:{r0.status}"}
                rec[f"q0_{key}"] = max(2.0 * (r0.objective - r.objective), 0.0)
        rec["pulls"] = {name: float((r.phi[model.pos[name]] - centers[model.pos[name]]) / model.sigma[name])
                        for name in model.names if model.sigma.get(name)}
    except (FloatingPointError, np.linalg.LinAlgError) as exc:
        return {"status": f"numerical_error:{type(exc).__name__}"}
    return rec


def summarise_toys(records, truth):
    ok = [r for r in records if r["status"] == "ok"]
    fails = {}
    for r in records:
        if r["status"] != "ok":
            fails[r["status"]] = fails.get(r["status"], 0) + 1
    out = {"n_toys": len(records), "n_ok": len(ok), "fit_failures": fails,
           "loose_convergence": int(sum(r["fit_status"] == "converged_loose" for r in ok)),
           "mean_iterations": float(np.mean([r["iterations"] for r in ok])) if ok else None}
    for key, t in (("B0", truth[0]), ("Bs", truth[1])):
        if not ok:
            out[key] = None
            continue
        mu = np.array([r[f"mu_{key}"] for r in ok])
        sg = np.array([r[f"sigma_{key}"] for r in ok])
        interior = np.array([not r[f"boundary_{key}"] for r in ok])
        cover = np.abs(mu - t) <= sg
        k, ni = int(cover[interior].sum()), int(interior.sum())
        lo, hi = wilson(k, ni, 1.0)
        pull = (mu - t) / sg
        out[key] = {
            "bias_mean": float(mu.mean() - t),
            "bias_standard_error": float(mu.std(ddof=1) / math.sqrt(len(mu))) if len(mu) > 1 else None,
            "std": float(mu.std(ddof=1)) if len(mu) > 1 else None, "mean_sigma_wald": float(sg.mean()),
            "pull_mean": float(pull.mean()), "pull_std": float(pull.std(ddof=1)) if len(pull) > 1 else None,
            "wald68_covered": k, "wald68_denominator_interior": ni,
            "wald68_coverage": (k / ni) if ni else None, "wald68_coverage_wilson68": [lo, hi],
            "boundary_fits": int((~interior).sum())}
        if f"q0_{key}" in ok[0]:
            q0 = np.array([r[f"q0_{key}"] for r in ok])
            out[key].update({"median_sqrt_q0": float(np.sqrt(np.median(q0))), "mean_q0": float(q0.mean())})
    names = sorted({k for r in ok for k in r["pulls"]})
    out["nuisance_pulls"] = {nm: {"mean": float(np.mean([r["pulls"][nm] for r in ok])),
                                  "std": float(np.std([r["pulls"][nm] for r in ok], ddof=1)) if len(ok) > 1 else None}
                             for nm in names}
    return out


TOY_LABELS = {
    "nominal_aux": "conditional toys: true nuisances and auxiliary measurements (prior centres) at nominal; only "
                   "Poisson bin fluctuations are repeated",
    "fluctuating_aux": "auxiliary measurements redrawn per toy from N(nominal, prior covariance); true nuisances nominal",
    "wald": "Wald interval mu_hat +- sigma_hat, sigma_hat from the expected information at the best fit including "
            "priors, 68.27% two-sided; boundary (mu_hat = 0) fits are excluded from the coverage denominator "
            "and counted separately; profile-likelihood intervals are not evaluated in toys",
    "not_calibration": "exploratory only: tiny N, Wald coverage is not discovery or limit calibration, and the "
                       "Asimov Z / 1.96 sigma UL conventions are not validated by these toys",
}


# ----------------------------------------------------------------------------- reporting
def to_jsonable(obj, counter=None):
    counter = {"non_finite": 0} if counter is None else counter
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v, counter) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v, counter) for v in obj]
    if isinstance(obj, np.ndarray):
        return to_jsonable(obj.tolist(), counter)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if not math.isfinite(v):
            counter["non_finite"] += 1
            return None
        return v
    return obj


def dump_json(obj, path):
    """Strict JSON (allow_nan=False); non-finite numbers become null and are counted in the output."""
    counter = {"non_finite": 0}
    clean = to_jsonable(obj, counter)
    if isinstance(clean, dict):
        clean["json_non_finite_replaced_by_null"] = counter["non_finite"]
    text = json.dumps(clean, indent=1, allow_nan=False)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(text + "\n")


def point_summary(point):
    sig = {}
    for s in SIGNALS:
        d = point.signal[s]
        sig[s] = {"eff": d["eff"], "unique_events": d["unique_events"], "candidate_rows": d["rows"],
                  "generated": point.generated[s], "mass_dtype": d["dtype"], "dscb": d["shape"], "yield_no_veto": d["yield"]}
    z = {f: {k: v for k, v in d.items() if k != "template"} for f, d in point.z.items()}
    return {"design": point.design, "cut": point.cut, "signals": sig,
            "pi0pi0": {k: v for k, v in point.pi0pi0.items() if k != "template"},
            "z_flavours": z, "z_total_frozen": point.z_total, "z_raw_total": point.z_raw_total,
            "z_mc_limited": point.z_mc_limited, "veto_factors": point.veto,
            "weights_per_candidate": point.notes["weights"]}


def build_models(point, scenario, ref, priors, z_total="free"):
    inputs = model_inputs(point, scenario, ref)
    models = {"frozen_baseline": Model(inputs, ModelConfig((), z_total, priors, "frozen_baseline")),
              "e5_constrained": Model(inputs, ModelConfig(GROUPS, z_total, priors, "e5_constrained"))}
    return inputs, models


def yields_dict(point, scenario):
    y = point.yields(scenario)
    return {"B0": y[0], "Bs": y[1], "Z_total": y[2], "pi0pi0": y[3]}


def sigma_log_breakdown(out, ref):
    """sigma(ln mu_Bs/mu_B0) for the stat-only and constrained likelihoods; HFLAV fragmentation counted once."""
    def slr(summary):
        return summary["signal_strength_covariance"]["sigma_log_Bs_over_B0"]
    base, cons = slr(out["frozen_baseline"]), slr(out["e5_constrained"])
    only = next(r for r in out["ladder"]["one_at_a_time"] if r["name"] == "only_production")
    p, rho = ref["priors_rel"], ref["corr_f_d_f_s"]
    hflav = math.sqrt(p["f_d"] ** 2 + p["f_s"] ** 2 - 2 * rho * p["f_d"] * p["f_s"])
    return {
        "frozen_baseline_stat_only": base,
        "e5_constrained_total": cons,
        "e5_constrained_includes": "HFLAV fragmentation f_d/f_s (rho=-0.633) and B(Z->bb) (production group), "
                                   "Z-flavour fractions, finite MC, pi0pi0 BF, hypothesis-only common response",
        "added_in_quadrature_by_all_nuisances": math.sqrt(max(cons ** 2 - base ** 2, 0.0)),
        "production_group_only_total": slr(only),
        "production_group_only_added_in_quadrature": math.sqrt(max(slr(only) ** 2 - base ** 2, 0.0)),
        "hflav_fragmentation_prior_only_for_comparison": hflav,
        "note": "report e5_constrained_total once: it already contains the HFLAV fragmentation term; adding "
                "hflav_fragmentation_prior_only_for_comparison to it would double count",
    }


def run_scenario(point, scenario, ref, priors, args, stress_specs):
    inputs, models = build_models(point, scenario, ref, priors, args.z_total)
    yld = yields_dict(point, scenario)
    out = {"yields": yld}
    out["frozen_baseline"] = asimov_summary(models["frozen_baseline"], yld)
    out["e5_constrained"] = asimov_summary(models["e5_constrained"], yld)
    ladder = {"cumulative": [], "one_at_a_time": []}
    for i in range(len(LADDER)):
        groups = tuple(g for step in LADDER[:i + 1] for g in step)
        m = Model(inputs, ModelConfig(groups, args.z_total, priors, "+" + "+".join(groups)))
        ladder["cumulative"].append(asimov_summary(m, yld, profile_intervals=False, profile_ul_fit=False))
        m1 = Model(inputs, ModelConfig(LADDER[i], args.z_total, priors, "only_" + LADDER[i][0]))
        ladder["one_at_a_time"].append(asimov_summary(m1, yld, profile_intervals=False, profile_ul_fit=False))
    out["ladder"] = ladder
    if args.z_total == "free":
        m = Model(inputs, ModelConfig(GROUPS, "constrained", priors, "e5_constrained_z_total_constrained"))
        out["variant_z_total_constrained"] = asimov_summary(m, yld, profile_intervals=False, profile_ul_fit=False)
    out["sigma_log_Bs_over_B0"] = sigma_log_breakdown(out, ref)
    out["stress"] = stress_scenarios(models["frozen_baseline"], models["e5_constrained"], stress_specs)
    if args.toys:
        out["toys"] = toy_block(models, args)
    return out, models


def toy_block(models, args):
    truths = {"sm": (1.0, 1.0), "b0_absent": (0.0, 1.0)}
    block = {"labels": TOY_LABELS, "n_toys": args.toys, "seed": args.seed, "with_q0": bool(args.toy_q0),
             "truths": {}}
    for tname in args.toy_truth:
        truth = truths[tname]
        recs = run_toys(models, args.toys, args.seed, truth, tuple(args.toy_aux), bool(args.toy_q0))
        block["truths"][tname] = {"truth_strengths": {"mu_B0": truth[0], "mu_Bs": truth[1]}, "likelihoods": {}}
        for (name, mode), rows in recs.items():
            label = "conditional" if name == "frozen_baseline" else (
                "nominal_aux" if mode == "nominal" else "fluctuating_aux")
            block["truths"][tname]["likelihoods"].setdefault(name, {})[label] = summarise_toys(rows, truth)
    return block


def sm_theory_context(ref, summary):
    ctx = {"in_likelihood": False, "note": "SM theory uncertainty of the CP-averaged B(B -> gamma gamma) is not "
           "a statistical or nuisance parameter anywhere in this module"}
    for key, br in (("B0", "B0"), ("Bs", "Bs")):
        th = ref["sm_theory"][br]
        up, dn = th["error_up"] / th["value"], th["error_down"] / th["value"]
        for lik in ("frozen_baseline", "e5_constrained"):
            ctx.setdefault(key, {})[f"experimental_rel_precision_{lik}"] = summary[lik]["rel_precision"][key]
        ctx[key].update({"theory_central": th["value"], "theory_rel_up": up, "theory_rel_down": dn,
                         "experimental_precision_below_theory_spread": bool(
                             summary["e5_constrained"]["rel_precision"][key] < min(up, dn))})
    return ctx


def parse_points(tokens, frozen_doc):
    out = []
    for tok in tokens:
        name, _, cut = tok.partition(":")
        if name not in frozen_doc["designs"]:
            raise ModelError(f"design {name!r} not in the frozen JSON")
        c = float(cut) if cut else float(frozen_doc["designs"][name]["best_cut_B0"])
        if repr(c) not in frozen_doc["designs"][name]["cuts"]:
            raise ModelError(f"cut {c} not in the frozen JSON for {name}")
        out.append((name, c))
    return out


def parse_stress(tokens):
    specs = []
    for tok in tokens:
        mass, _, res = tok.partition(":")
        specs.append((f"mass{float(mass):+.4g}_res{float(res):.3g}", float(mass), float(res)))
    return specs


def summary_table(points):
    """Compact consumer view: Z, precision, full 2x2 strength covariance and UL for the two named likelihoods."""
    out = {}
    for key, entry in points.items():
        out[key] = {}
        for scen, sc in entry["scenarios"].items():
            row = {}
            for lik in ("frozen_baseline", "e5_constrained"):
                a = sc[lik]
                c = a["signal_strength_covariance"]
                row[lik] = {"Z_B0": a["Z_B0"], "Z_Bs": a["Z_Bs"], "rel_precision": a["rel_precision"],
                            "signal_strength_covariance": c["matrix"], "correlation": c["correlation"],
                            "sigma_log_Bs_over_B0": c["sigma_log_Bs_over_B0"],
                            "expected_ul_bf_B0": {"fisher_frozen_convention": a["expected_ul_B0"]["fisher"]["bf"],
                                                  "profile": a["expected_ul_B0"]["profile"].get("bf")}}
            out[key][scen] = row
    return out


def run(args):
    import pandas as pd
    ref = load_reference(args.reference, args.theory_config)
    frozen_doc = read_json(args.frozen_json)
    meta = read_json(str(args.cands) + ".meta.json")
    points = parse_points(args.points, frozen_doc)
    calibration = load_response_calibration(args.response_calibration) if args.response_calibration else None
    mass_sig = args.response_mass_sigma if calibration is None else calibration["mass_scale_relative_sigma"]
    res_sig = args.response_resolution_sigma if calibration is None else calibration["resolution_relative_sigma"]
    priors = priors_from_reference(ref, mass_sig, res_sig, args.min_effective_count)
    columns = list(dict.fromkeys(["score", "event", "mass_nominal", "truth", "kind", "sample", "file"]
                                 + [mass_column(d) for d, _ in points]))
    frame = pd.read_parquet(args.cands, columns=columns)
    result = {
        "schema_version": SCHEMA_VERSION, "status": STATUS,
        "purpose": "E5 pilot: simultaneous B0/Bs likelihood with named nuisances on the frozen templates; "
                   "the frozen 2026-12-10 baseline is reproduced first and left unchanged",
        "inputs": {"arguments": {k: (v if isinstance(v, (int, float, bool, type(None))) else
                                     ([str(x) for x in v] if isinstance(v, list) else str(v)))
                                 for k, v in vars(args).items()},
                   "cands": str(args.cands), "frozen_json": str(args.frozen_json),
                   "reference": str(args.reference), "theory_config": str(args.theory_config),
                   "veto_json": str(args.veto_json),
                   "sha256": {k: sha256(v) for k, v in (("cands", args.cands), ("frozen_json", args.frozen_json),
                                                        ("reference", args.reference),
                                                        ("theory_config", args.theory_config),
                                                        ("veto_json", args.veto_json))},
                   "software": {"python": platform.python_version(), "numpy": np.__version__,
                                "pandas": pd.__version__, "scipy": __import__("scipy").__version__}},
        "reference_inputs": {k: ref[k] for k in ("priors_rel", "corr_f_d_f_s", "pi0pi0_bf", "b_pi0_gg",
                                                  "b_pi0_gg_error", "provenance")},
        "response": {"status": "hypothesis_only" if calibration is None else calibration["status"],
                     "calibration": calibration,
                     "mass_scale_relative_sigma": mass_sig, "resolution_relative_sigma": res_sig,
                     "note": "no calibrated detector-response uncertainty exists for these designs; the widths are "
                             "explicit stress hypotheses, not measurements"},
        "conventions": {"significance": "Asimov sqrt(2 Delta NLL), other free components profiled, pi0pi0 fixed in the "
                                        "frozen baseline",
                        "fisher": "inverse expected information of all free parameters at the Asimov point",
                        "ul": f"max({UL_SIGMA} sigma, {UL_FLOOR_EVENTS} events) at the B0-absent Asimov point: an "
                              "Asimov expectation, not an observed limit",
                        "interval_toys": TOY_LABELS["wald"],
                        "nuisance_parametrisation": "yield nuisances are log-multipliers with Gaussian priors of "
                                                    "the relative error (first-order equal to a Gaussian relative error)",
                        "z_total": args.z_total, "min_effective_count": args.min_effective_count},
        "points": {}, "limitations": LIMITATIONS,
    }
    for design, cut in points:
        veto = veto_factors(design, args.veto_json)
        point = reconstruct_point(frame, meta, ref, design, cut, veto,
                                  slice_weight=frozen.slice_weight_of(frozen_doc))
        report = closure_report(point, frozen_doc, ref)
        enforce_closure(report)
        entry = {"reconstruction": point_summary(point),
                 "closure": {k: v for k, v in report.items() if k != "failed"}, "scenarios": {}}
        for scen in SCENARIOS:
            sc, _ = run_scenario(point, scen, ref, priors, args, parse_stress(args.stress))
            sc["sm_theory_context"] = sm_theory_context(ref, sc)
            entry["scenarios"][scen] = sc
        result["points"][f"{design}:{cut}"] = entry
        print(f"{design} cut {cut}: closure {report['n_metrics']} metrics OK; "
              + " | ".join(f"{s}: Z(B0) base {entry['scenarios'][s]['frozen_baseline']['Z_B0']:.4f} "
                           f"constrained {entry['scenarios'][s]['e5_constrained']['Z_B0']:.4f}" for s in SCENARIOS),
              flush=True)
    result["summary"] = summary_table(result["points"])
    dump_json(result, args.out)
    print("wrote", args.out)
    return result


LIMITATIONS = [
    "Pilot, not frozen: the frozen 2026-12-10 baseline is only reproduced; nuisance-enabled numbers are new named scenarios.",
    "No control region, data-driven sideband or new peaking component exists; E2 mass-only rates are not used as BDT-selected predictions.",
    "Detector-response widths are hypothesis-only; no calibration exists for these designs and no regenerated-Delphes closure enters.",
    "Light-flavour veto factors (factorisation) and the exponential Z shape form are assumptions and carry no nuisance.",
    "Finite-MC priors use Kish effective counts in a Gaussian-in-log approximation; low-count flavours are flagged and unconstrained by MC.",
    "B(pi0 -> gamma gamma) has no uncertainty in the repository; B(B0 -> pi0 pi0) carries the PDG 2026 measured error only.",
    "PDG Z-flavour fraction correlations are not in the repository and are not modelled; N_Z has no uncertainty (E1).",
    "Signal selection-efficiency MC statistics (~0.35%), signal-model DSCB parameter errors and training contamination of the pi0pi0 and signal samples are not nuisances.",
    "The SM theory uncertainty is context only; the 5 sigma Asimov benchmark and the 1.96 sigma UL are not validated by toys.",
    "Toys are tiny and exploratory: Wald coverage is not discovery or limit calibration.",
]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cands", required=True, help="frozen candidate Parquet (+ .meta.json sidecar)")
    p.add_argument("--frozen-json", default=str(REPO / "docs/data/gg_sm_reach_20261210.json"))
    p.add_argument("--reference", default=str(REPO / "config/radiative_bf_reference.json"))
    p.add_argument("--theory-config", default=str(REPO / "config/gg_b0_bs_theory_20261211.json"))
    p.add_argument("--veto-json", default=str(REPO / "docs/data/gg_pi0_veto_designs_angular_20261206.json"))
    p.add_argument("--points", nargs="+", default=["best", "idea_crystal"],
                   help="design or design:cut (cut from the frozen JSON; default the frozen best_cut_B0)")
    p.add_argument("--z-total", choices=("free", "constrained"), default="free")
    p.add_argument("--min-effective-count", type=float, default=5.0)
    p.add_argument("--response-mass-sigma", type=float, default=1.e-3,
                   help="hypothesis-only prior width of the common relative mass scale")
    p.add_argument("--response-resolution-sigma", type=float, default=0.10,
                   help="hypothesis-only prior width of the common relative resolution scale")
    p.add_argument("--response-calibration", help="optional calibrated common-response JSON (strict schema)")
    p.add_argument("--stress", nargs="*", default=["0.0005:1.0", "0:1.2", "0:0.8", "0.0005:1.2"],
                   help="hypothesis-only data-side common stress MASS_SCALE:RESOLUTION_SCALE")
    p.add_argument("--toys", type=int, default=40)
    p.add_argument("--toy-truth", nargs="+", choices=("sm", "b0_absent"), default=["sm"])
    p.add_argument("--toy-aux", nargs="+", choices=("nominal", "fluctuate"), default=["nominal", "fluctuate"])
    p.add_argument("--toy-q0", action="store_true",
                   help="also fit the mu = 0 nulls in every toy (adds sqrt(q0) summaries; ~4x slower)")
    p.add_argument("--seed", type=int, default=20261211)
    p.add_argument("--out", required=True)
    args = p.parse_args()
    try:
        run(args)
    except ClosureError as exc:
        print(f"CLOSURE FAILURE: {exc}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
