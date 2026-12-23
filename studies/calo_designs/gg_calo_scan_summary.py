#!/usr/bin/env python3
"""Summarize the bounded 1k granularity x energy-resolution scan."""
import json
from pathlib import Path
import numpy as np
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
DESIGN = REPO / "config/calo_designs_scan_gg_20261217.json"
FILES = {
    "Bs2gg": REPO / "outputs/analysis/studies/calo_container_scan_bs_1000.root",
    "Bd2gg": REPO / "outputs/analysis/studies/calo_container_scan_bd_1000.root",
}
OUT = REPO / "docs/data/gg_calo_scan_20261217.json"
FIG = REPO / "studies/calo_designs/figures/gg_calo_scan_20261217.png"


def robust_sigma(x):
    q16, q84 = np.quantile(x, [0.16, 0.84])
    q25, q75 = np.quantile(x, [0.25, 0.75])
    return float((q84 - q16) / 2.0), float((q75 - q25) / 1.349)


def main():
    designs = json.loads(DESIGN.read_text())["designs"]
    names = [d["name"] for d in designs]
    out = {
        "schema_version": 1,
        "name": "gg_calo_scan_20261217",
        "status": "bounded_1k_signal_scan_not_frozen",
        "design_table": str(DESIGN.relative_to(REPO)),
        "inputs": {k: str(p.relative_to(REPO)) for k, p in FILES.items()},
        "event_limit_per_sample": 1000,
        "angular_model": "generic Gaussian 0.5 mrad fixed for all rows; pointing off",
        "designs": {},
        "samples": {},
        "limitations": [
            "Bounded 1k Bs and 1k B0 Stage-0 samples; no Z->bb background scan in this run.",
            "Angular resolution is intentionally fixed at 0.5 mrad so that tower merging and energy resolution vary independently.",
            "Signal prompt photons are largely isolated, so tower granularity changes little in these signal-only width numbers; the separate pi0/eta neutral-veto study is the granularity-sensitive observable.",
            "These are response/width checks, not a new Asimov reach fit or a frozen detector recommendation.",
        ],
    }
    for d in designs:
        out["designs"][d["name"]] = {k: d.get(k) for k in
            ("stochastic", "constant", "electronics", "angular", "merge_mode", "merge_size", "threshold_gev")}
        out["designs"][d["name"]]["note"] = d.get("note", "")
    data = {}
    for sample, path in FILES.items():
        with uproot.open(path) as f:
            tree = f["events"]
            cols = []
            for n in names:
                cols += [f"emu_{n}_gg_mass", f"emu_{n}_gg_truth_matched"]
            a = tree.arrays(cols)
        ds = {}
        for n in names:
            import awkward as ak
            m = ak.to_numpy(ak.flatten(a[f"emu_{n}_gg_mass"])).astype(float)
            t = ak.to_numpy(ak.flatten(a[f"emu_{n}_gg_truth_matched"])).astype(int)
            mm = m[t == 1]
            w1, w2 = robust_sigma(mm)
            ds[n] = {"n_candidates": int(len(m)), "n_matched": int(len(mm)),
                     "mass_median_gev": float(np.median(mm)),
                     "sigma_q16_q84_mev": 1e3 * w1,
                     "sigma_iqr_mev": 1e3 * w2}
        out["samples"][sample] = ds
        data[sample] = ds
    OUT.write_text(json.dumps(out, indent=2) + "\n")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    for ax, sample in zip(axes, ("Bs2gg", "Bd2gg")):
        ds = data[sample]
        labels = names
        vals = [ds[n]["sigma_q16_q84_mev"] for n in names]
        colors = ["#1f4e79" if n == "scan_g020_e1" else "#7fa7c9" for n in names]
        ax.bar(range(len(labels)), vals, color=colors)
        ax.set_xticks(range(len(labels)), [n.replace("scan_", "") for n in labels], rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("matched 4-6.5 GeV mass width [MeV]")
        ax.set_title(f"{sample}: 1k signal scan")
        ax.grid(axis="y", alpha=0.25)
    fig.suptitle("Bounded granularity x energy scan (fixed 0.5 mrad angular)", fontsize=11)
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", OUT, FIG)
    for s in ("Bs2gg", "Bd2gg"):
        print(s, {n: round(data[s][n]["sigma_q16_q84_mev"], 1) for n in names})


if __name__ == "__main__":
    main()
