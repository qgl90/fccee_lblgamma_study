#!/usr/bin/env python3
"""Make presentation-ready 1D Physics/Zbb plots after the v3 offline cuts."""

# Author: Renato Quagliani (rquaglia@cern.ch)

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq
import v3_plot_style  # noqa: F401 - activates mplhep LHCb style


SUMMARY_SPECS = (
    ("lb_mass", np.linspace(4.7, 6.5, 46), r"$m(\Lambda\gamma)$ [GeV]"),
    ("lb_E", np.linspace(10.5, 45., 48), r"$E(\Lambda_b)$ [GeV]"),
    ("iso_R03_all_energy_over_gamma_E", np.linspace(0., 4., 51),
     r"Photon $R=0.3$: $\Sigma E_{\rm other}/E_\gamma$"),
    ("d_pi0", np.linspace(0., .8, 51),
     r"$\min_{\gamma'}|m(\gamma\gamma')-m_{\pi^0}|$ [GeV]"),
)
KINEMATICS_SPECS = (
    ("proton_p", np.linspace(0., 45., 46), r"Proton $p$ [GeV]"),
    ("pion_p", np.linspace(0., 45., 46), r"Pion $p$ [GeV]"),
    ("lambda_p", np.linspace(0., 45., 46), r"$\Lambda^0$ $p$ [GeV]"),
    ("gamma_E", np.linspace(0., 45., 46), r"Photon $E$ [GeV]"),
)
RECOIL_SPECS = (
    ("z_partial_deltaE", np.linspace(-65., 5., 51), r"Partial recoil $\Delta E$ [GeV]"),
    ("z_partial_deltaP", np.linspace(0., 40., 51), r"Partial recoil $\Delta P$ [GeV]"),
    ("lb_thrust_cos", np.linspace(-1., 1., 51), r"$\cos(\Lambda_b,\,\mathrm{thrust})$"),
    ("lambda_flight_xyz_sig", np.linspace(0., 100., 51), r"$\Lambda^0$ 3D flight significance"),
)
ALL_SPECS = (*SUMMARY_SPECS, *KINEMATICS_SPECS, *RECOIL_SPECS)


def read(paths, truth_value):
    data = {name: [] for name, _, _ in ALL_SPECS}
    for path in paths:
        table = pq.read_table(path, columns=["truth_matched", *data])
        truth = table["truth_matched"].to_numpy(zero_copy_only=False) == 1
        mask = truth if truth_value else ~truth
        for name in data:
            data[name].append(table[name].to_numpy(zero_copy_only=False)[mask])
    return {name: np.concatenate(pieces) for name, pieces in data.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference-dir", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    signal_path = args.reference_dir / "signal_-1.parquet"
    zbb_paths = sorted(args.reference_dir.glob("zbb_*.parquet"))
    if not signal_path.is_file() or not zbb_paths:
        ap.error("Need signal_-1.parquet and Zbb candidate shards")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    signal = read([signal_path], True)
    zbb = read(zbb_paths, False)
    counts = {"direct_signal_candidates": len(signal["lb_mass"]),
              "nonmatched_zbb_candidates": len(zbb["lb_mass"]),
              "zbb_shards": len(zbb_paths)}
    outputs = []
    for filename, specs in (("offline_signal_zbb_1d.png", SUMMARY_SPECS),
                            ("offline_kinematics_1d.png", KINEMATICS_SPECS),
                            ("offline_recoil_1d.png", RECOIL_SPECS)):
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.4), constrained_layout=True)
        for ax, (name, edges, xlabel) in zip(axes.flat, specs):
            for values, label, color in ((signal[name], "Truth-matched Physics", "#2563a6"),
                                         (zbb[name], "Nonmatched Z→bb", "#d97931")):
                valid = values[np.isfinite(values) & (values > -998.)]
                ax.stairs(np.histogram(valid, edges)[0] / len(values), edges,
                          label=f"{label} (n={len(values):,})",
                          linewidth=1.6, color=color)
            ax.set(xlabel=xlabel, ylabel="Fraction of selected candidates / bin")
            ax.grid(alpha=.2)
            if name == "d_pi0":
                no_s = 1-np.mean(np.isfinite(signal[name]))
                no_b = 1-np.mean(np.isfinite(zbb[name]))
                ax.text(.98, .97, f"No partner: {no_s:.1%} signal, {no_b:.2%} Zbb",
                        transform=ax.transAxes, ha="right", va="top", fontsize=9,
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": .85})
        axes.flat[0].legend(fontsize=8)
        fig.suptitle("v3 Stage 1 + offline: Λ⁰ ±12.5 MeV, Λb E≥10.5 GeV, no photon veto")
        output = args.output_dir / filename
        fig.savefig(output, dpi=180)
        plt.close(fig)
        outputs.append(str(output))
    manifest = {"command": sys.argv,
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "reference_dir": str(args.reference_dir),
                "signal_file": str(signal_path), "zbb_files": [str(p) for p in zbb_paths],
                "selection": "m(Lambda gamma) 4.7-6.5 GeV; |m(p pi)-1.115683| <= 0.0125 GeV; Lb E >=10.5 GeV; no photon veto",
                "normalization": "each histogram bin / all selected candidates in its category; no-partner d_pi0 is +inf and not drawn",
                "counts": counts, "plots": outputs}
    (args.output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    print(json.dumps({"plots": outputs, "counts": counts}, indent=2))


if __name__ == "__main__":
    main()
