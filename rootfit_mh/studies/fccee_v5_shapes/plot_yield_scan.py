#!/usr/bin/env python3
"""sigma(alpha_gamma) vs dataset size: toys with nData = k x (S + B) at fixed purity (run_yield_scan.sh).

Reads toy_summary.json (analyze_toys.py) of the reference toys (k = 1) and of each
<reference>_nscale<k> directory. Scaling nData at fixed f_sig is scaling N_Z, so the
upper axis gives the equivalent number of Z decays. The dashed curve is
sigma(1) / sqrt(k), the purely statistical expectation.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "presentations/v5_sensitivity_talk_20261007/plots"))
import talk_style as ts  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

N_Z = 6e12


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", type=Path, required=True, help="toy directory of the k = 1 toys")
    ap.add_argument("--scan-base", type=Path, required=True, help="directory holding <scenario>_nscale<k>/")
    ap.add_argument("--scenario", default="lambda3_arm_narrow")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    pts = []
    for d in [args.reference] + sorted(args.scan_base.glob(f"{args.scenario}_nscale*")):
        t = d / "toy_summary.json"
        if not t.is_file():
            continue
        k = 1.0 if d == args.reference else float(d.name.split("_nscale")[1].replace("p", "."))
        s = json.loads(t.read_text())
        a = s["alphaG"]
        pts.append({"k": k, "dir": str(d), "toys": s["toys"], "sigma": a["mean_error"], "rms": a["rms_fit"],
                    "rms_err": a["rms_fit"] / np.sqrt(2 * (s["toys"] - 1)), "pull_width": a["pull_width"],
                    "mean_fit": a["mean_fit"], "generated": a["generated"]})
    pts.sort(key=lambda p: p["k"])
    ref = next(p for p in pts if p["k"] == 1.0)
    k = np.array([p["k"] for p in pts])
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    x = np.geomspace(0.2, 2.9, 200)
    ax.plot(x, ref["sigma"] / np.sqrt(x), "--", color=ts.COLORS["aux"], label=r"$\sigma(1)/\sqrt{k}$")
    ax.errorbar(k, [p["rms"] for p in pts], yerr=[p["rms_err"] for p in pts], fmt="s", ms=5, mfc="white",
                color=ts.COLORS["comb"], label=r"RMS of fitted $\alpha_\gamma$")
    ax.plot(k, [p["sigma"] for p in pts], "o", ms=6, color=ts.COLORS["signal"], label=r"mean fit error $\sigma(\alpha_\gamma)$")
    ax.set(xscale="log", yscale="log", xlabel=r"dataset scale $k$  ($n_{\rm data}=k\,(S+B)$, fixed purity)",
           ylabel=r"$\sigma(\alpha_\gamma)$")
    ax.set_xticks([0.25, 0.5, 1, 2]); ax.set_xticklabels(["1/4", "1/2", "1", "2"])
    ax.minorticks_off()
    ax.set_yticks([0.003, 0.004, 0.006, 0.008]); ax.set_yticklabels(["0.003", "0.004", "0.006", "0.008"])
    ax.set_xlim(0.2, 2.9); ax.set_ylim(0.0024, 0.0145)
    top = ax.secondary_xaxis("top", functions=(lambda v: v * N_Z / 1e12, lambda v: v * 1e12 / N_Z))
    top.set_xlabel(r"equivalent $N_Z$ [$10^{12}$]"); top.set_xticks([1.5, 3, 6, 12]); top.set_xticklabels(["1.5", "3", "6", "12"])
    top.minorticks_off()
    ts.label(ax, sub=rf"toys at $\alpha_\gamma={ref['generated']:.2f}$, baseline selection; $k=1$: $N_Z=6\times10^{{12}}$",
             loc="right")
    ax.legend(loc="lower left")
    for p in pts:
        ax.annotate(f"{100 * p['sigma'] / p['generated']:.2f}%", (p["k"], p["sigma"]), textcoords="offset points",
                    xytext=(6, 6), fontsize=10, color=ts.COLORS["signal"])
    ts.save(fig, args.output.name, args.output.parent)
    (args.output.with_suffix(".json")).write_text(json.dumps(pts, indent=1) + "\n")
    for p in pts:
        print(f"k={p['k']:.2f} toys {p['toys']} sigma {p['sigma']:.5f} rms {p['rms']:.5f}+-{p['rms_err']:.5f} "
              f"sigma*sqrt(k) {p['sigma'] * np.sqrt(p['k']):.5f} pull width {p['pull_width']:.2f}")


if __name__ == "__main__":
    main()
