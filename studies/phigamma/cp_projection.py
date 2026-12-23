#!/usr/bin/env python3
"""Statistical precision on S, C and A_DeltaGamma of Bs -> phi gamma per calorimeter design, without background.

  P(t, q) ~ exp(-Gs t) { cosh(DGs t/2) - A sinh(DGs t/2) + q D [C cos(dms t) - S sin(dms t)] },   q = +-1, D = sqrt(eps_eff)

(form of LHCb 1905.06284 and CEPC 2512.23992; docs/NEW_PHYSICS_REVIEW_2026-12-23.md, section 3). The measured time is t plus
a residual taken from the simulated, selected and truth-matched candidates of each design (Stage 1 chain), in four bins of
true decay time, so tails and the growth with t are included. One average resolution per time bin: no per-event errors.
Errors: Fisher information of the (S, C, A, Gs, DGs) shape fit, Gs and DGs constrained to HFLAV. Yield is not a constraint.
Checks: (1) CEPC inputs against their published statistical errors; (2) toys with sampled events and a binned likelihood fit.

  myenv/bin/python studies/phigamma/cp_projection.py --out OUT.json [--dir STAGE1_DIR] [--toys 200]
"""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
DESIGNS = ("delphes", "idea_delphes", "cld", "allegro", "grainita", "idea_crystal", "best")
GS, DGS, DMS = 0.6600, 0.0783, 17.765  # ps^-1; HFLAV/PDG 2026
GS_ERR, DGS_ERR, GS_DGS_CORR = 0.0024, 0.0035, -0.09
TRUTH = {"SM": (0., 0.005, 0.047), "LHCb central values": (0.43, 0.11, -0.67)}  # S, C, A; SM: MXZ
TAG = (0.236, 0.374, 0.5)
EDGES = np.arange(-1., 12.0001, 0.01)  # ps; 0.35 ps oscillation period
MID, WIDTH = (EDGES[1:] + EDGES[:-1]) / 2, 0.01
PAR = ("S", "C", "A")


def basis(t, gs=GS, dgs=DGS):
    """exp x {cosh, sinh, cos, sin} at true time t."""
    e = np.where(t > 0, np.exp(-gs * np.maximum(t, 0)), 0.)
    return np.array([e * np.cosh(dgs * t / 2), e * np.sinh(dgs * t / 2), e * np.cos(DMS * t), e * np.sin(DMS * t)])


class Resolution:
    """Residuals t_reco - t_true in bins of true time, folded with the decay rate on the grid of measured times."""

    def __init__(self, true, residual, bins=4):
        self.edges = np.quantile(true, np.linspace(0, 1, bins + 1)); self.edges[0], self.edges[-1] = -np.inf, np.inf
        self.k = np.digitize(true, self.edges[1:-1]); self.residual = residual

    def fold(self, gs=GS, dgs=DGS, weight=None):
        w = np.ones(len(self.k)) if weight is None else weight
        w = w / np.bincount(self.k, w)[self.k]
        t = MID[None, :] - self.residual[:, None]
        inside = (t > self.edges[self.k][:, None]) & (t <= self.edges[self.k + 1][:, None])
        return np.einsum("i,bij->bj", w, basis(t, gs, dgs) * inside)

    def sample(self, t, rng):
        k, out = np.digitize(t, self.edges[1:-1]), np.empty(len(t))
        for b in np.unique(k):
            out[k == b] = rng.choice(self.residual[self.k == b], int((k == b).sum()))
        return t + out


def gaussian(sigma, n=801):
    """Same interface for a Gaussian resolution, all times in one bin."""
    from statistics import NormalDist
    x = np.array([NormalDist().inv_cdf((i + 0.5) / n) for i in range(n)]) * sigma
    return Resolution(np.arange(n, dtype=float), x, bins=1)


def pdf(f, truth, dilution):
    """Normalised density per (tag, time bin), and its derivatives in S, C, A."""
    s, c, a = truth
    cosh, sinh, cos, sin = f
    rate = np.array([cosh - a * sinh + q * dilution * (c * cos - s * sin) for q in (1, -1)])
    grad = np.array([[-q * dilution * sin for q in (1, -1)], [q * dilution * cos for q in (1, -1)], [-sinh, -sinh]])
    n = rate.sum()
    return rate / n, grad / n - rate * grad.sum(axis=(1, 2))[:, None, None] / n**2


def precision(res, truth, eps, n_events, weight=None, constraint=(GS_ERR, DGS_ERR, GS_DGS_CORR)):
    d = np.sqrt(eps)
    p, g = pdf(res.fold(weight=weight), truth, d)
    grads, h = list(g), 1e-3
    if constraint:
        for up, down in (((GS + h, DGS), (GS - h, DGS)), ((GS, DGS + h), (GS, DGS - h))):
            grads.append((pdf(res.fold(*up, weight), truth, d)[0] - pdf(res.fold(*down, weight), truth, d)[0]) / (2 * h))
    grads, ok = np.array(grads), p > 0
    info = n_events * np.einsum("ax,bx->ab", grads[:, ok] / p[ok], grads[:, ok])
    if constraint:
        eg, ed, rho = constraint
        info[3:, 3:] += np.linalg.inv([[eg**2, rho * eg * ed], [rho * eg * ed, ed**2]])
    return dict(zip(PAR, np.sqrt(np.diag(np.linalg.inv(info)))[:3]))


def toys(res, truth, eps, n_events, n_toys, rng):
    """Sampled events, binned likelihood fit of S, C, A (Gs, DGs known). Independent of the folding for the generation."""
    d, f = np.sqrt(eps), res.fold()
    grid = np.linspace(0, 14, 28001); fits, errs = [], []
    s, c, a = truth
    b = basis(grid + 1e-9)
    rates = [b[0] - a * b[1] + q * d * (c * b[2] - s * b[3]) for q in (1, -1)]
    cum = np.cumsum(np.concatenate(rates)); cum /= cum[-1]
    for _ in range(n_toys):
        i = np.searchsorted(cum, rng.random(n_events))
        t = grid[i % len(grid)] + rng.random(n_events) * (grid[1] - grid[0])
        reco, first = res.sample(t, rng), i < len(grid)
        n = np.array([np.histogram(reco[first], EDGES)[0], np.histogram(reco[~first], EDGES)[0]], float)
        x = np.array([0., 0., 0.])
        for _ in range(8):  # Fisher scoring
            p, g = pdf(f, x, d)
            ok = p > 0
            cov = np.linalg.inv(n.sum() * np.einsum("ax,bx->ab", g[:, ok] / p[ok], g[:, ok]))
            step = cov @ np.einsum("ax,x->a", g[:, ok] / p[ok], n[ok]); x = x + step
            if np.all(abs(step) < 1e-7):
                break
        fits.append(x); errs.append(np.sqrt(np.diag(cov)))
    fits, errs = np.array(fits), np.array(errs)
    pull = (fits - np.array(truth)) / errs
    return {p: {"mean_error": float(errs[:, i].mean()), "rms": float(fits[:, i].std(ddof=1)), "pull_mean": float(pull[:, i].mean()),
                "pull_width": float(pull[:, i].std(ddof=1))} for i, p in enumerate(PAR)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", type=Path, default=Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/bs2phigamma_v6_chain_20261223"))
    ap.add_argument("--review", type=Path, default=REPO / "docs/data/bs2phigamma_chain_20261223.json")
    ap.add_argument("--out", type=Path, required=True); ap.add_argument("--toys", type=int, default=200)
    ap.add_argument("--bootstrap", type=int, default=40)
    a = ap.parse_args()
    ref = json.loads((REPO / "config/radiative_bf_reference.json").read_text())
    v = lambda x: x["value"] if isinstance(x, dict) else x  # noqa: E731
    produced = v(ref["N_Z"]) * v(ref["B_Zbb"]) * 2 * v(ref["f_s"]) * v(ref["modes"]["Bs_phigamma"]) * v(ref["B_phi_KK"])
    review = json.loads(a.review.read_text())["review"]["designs"]
    rng = np.random.default_rng(20261223)
    out = {"produced_decays": produced, "inputs": {"Gs": [GS, GS_ERR], "DGs": [DGS, DGS_ERR], "correlation": GS_DGS_CORR, "dms": DMS},
           "truth": TRUTH, "background": "none", "resolution_input": str(a.dir), "designs": {}}

    # Check 1: CEPC, 943,000 events, 23.6%, 76 fs, their truth values; published statistical errors S 0.010, C 0.009, A 0.021.
    # They hold 7% background, which is absent here.
    cepc = precision(gaussian(0.076), TRUTH["LHCb central values"], 0.236, 943000, constraint=None)
    out["check_cepc"] = {"ours_no_background": cepc, "published": {"S": 0.010, "C": 0.009, "A": 0.021}}
    print("CEPC inputs:", {k: round(x, 4) for k, x in cepc.items()}, "published S .010 C .009 A .021", flush=True)

    for d in DESIGNS:
        t = uproot.open(a.dir / d / "phi_signal.root")["events"].arrays(["bp_truth_matched", "bp_t_valid", "bp_t", "bp_t_vertex", "bp_t_true"])
        m = (t.bp_truth_matched == 1) & (t.bp_t_valid == 1)
        get = lambda c: ak.to_numpy(ak.flatten(t[c][m])).astype(float)  # noqa: E731
        true, n = get("bp_t_true"), produced * review[d]["signal"]["matched_in_peak"]["events"] / 1000.
        r = out["designs"][d] = {"events": n, "simulated": len(true)}
        for method, col in (("direction", "bp_t"), ("vertex", "bp_t_vertex")):
            res = Resolution(true, get(col) - true)
            r[method] = {name: {f"{e:g}": precision(res, x, e, n) for e in TAG} for name, x in TRUTH.items()}
            r[method]["SM, CEPC-era Gs and DGs errors"] = {"0.236": precision(res, TRUTH["SM"], 0.236, n, constraint=(0.00072, 0.0024, GS_DGS_CORR))}
            r[method]["SM, Gs and DGs known"] = {"0.236": precision(res, TRUTH["SM"], 0.236, n, constraint=None)}
            boot = [precision(res, TRUTH["SM"], 0.236, n, np.bincount(rng.integers(0, len(true), len(true)), minlength=len(true)).astype(float),
                              constraint=None) for _ in range(a.bootstrap)]
            r[method]["simulation_error_0.236"] = {p: float(np.std([b[p] for b in boot])) for p in PAR}
            print(f"{d:13s} {method:9s} N={n:.3g}", {e: {p: round(x, 4) for p, x in y.items()} for e, y in r[method]["SM"].items()},
                  "+-", {p: round(x, 4) for p, x in r[method]["simulation_error_0.236"].items()}, flush=True)
            if d == "delphes" and method == "direction" and a.toys:
                # Check 2, on 1/10 of the sample; compared with the Fisher errors for the same number of events.
                k = int(n / 10)
                out["check_toys"] = {"events": k, "toys": a.toys, "fisher": precision(res, TRUTH["SM"], 0.236, k, constraint=None),
                                     "fit": toys(res, TRUTH["SM"], 0.236, k, a.toys, rng)}
                print("toys:", json.dumps(out["check_toys"]), flush=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
