#!/usr/bin/env python3
"""Summarise Lb2LGamma toy fits: alpha_gamma precision, bias and pulls.

Reads the merged treeToys of run_fccee_toys.sh (branches <var>_Gen/_Fit/_Err/_Pull
for fSig, alphaG, CombSlopenCombBkg; the macro's CombSlopenCombBkg_Fit/_Err store
the generated value, so only its _Pull is used). Writes toy_summary.json and
toy_pulls.png into the toy directory.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("toy_dir", type=Path)
    ap.add_argument("--label", default="")
    args = ap.parse_args()
    t = uproot.open(args.toy_dir / "toys_merged.root")["treeToys"].arrays(library="np")
    n = len(t["alphaG_Fit"])
    out = {"toys": n, "label": args.label}
    for v in ("alphaG", "fSig"):
        fit, err, pull = t[f"{v}_Fit"], t[f"{v}_Err"], t[f"{v}_Pull"]
        out[v] = {"generated": float(t[f"{v}_Gen"][0]), "mean_fit": float(fit.mean()),
                  "rms_fit": float(fit.std(ddof=1)), "mean_error": float(err.mean()),
                  "pull_mean": float(pull.mean()), "pull_mean_error": float(pull.std(ddof=1) / np.sqrt(n)),
                  "pull_width": float(pull.std(ddof=1)), "pull_width_error": float(pull.std(ddof=1) / np.sqrt(2 * (n - 1)))}
    p = t["CombSlopenCombBkg_Pull"]
    out["CombSlopenCombBkg"] = {"pull_mean": float(p.mean()), "pull_width": float(p.std(ddof=1))}
    (args.toy_dir / "toy_summary.json").write_text(json.dumps(out, indent=1) + "\n")

    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    a = out["alphaG"]
    axes[0].hist(t["alphaG_Fit"], 25, histtype="step", color="k")
    axes[0].axvline(a["generated"], color="r", ls="--")
    axes[0].set(xlabel=r"fitted $\alpha_\gamma$", ylabel="toys",
                title=f"mean {a['mean_fit']:.4f}, RMS {a['rms_fit']:.4f}")
    axes[1].hist(t["alphaG_Err"], 25, histtype="step", color="k")
    axes[1].set(xlabel=r"fitted $\sigma(\alpha_\gamma)$", title=f"mean {a['mean_error']:.4f}")
    bins = np.linspace(-4, 4, 33)
    for v, c in (("alphaG", "k"), ("fSig", "tab:blue")):
        axes[2].hist(t[f"{v}_Pull"], bins, histtype="step", color=c,
                     label=f"{v}: {out[v]['pull_mean']:+.2f}±{out[v]['pull_mean_error']:.2f}, "
                           f"w {out[v]['pull_width']:.2f}±{out[v]['pull_width_error']:.2f}")
    x = np.linspace(-4, 4, 200)
    axes[2].plot(x, n * (bins[1] - bins[0]) * np.exp(-x**2 / 2) / np.sqrt(2 * np.pi), "r:", label="N(0,1)")
    axes[2].set(xlabel="pull", title="pulls"); axes[2].legend(frameon=False, fontsize=8)
    fig.suptitle(f"{args.label}  ({n} toys)", fontsize=11)
    fig.tight_layout(); fig.savefig(args.toy_dir / "toy_pulls.png", dpi=160); plt.close(fig)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
