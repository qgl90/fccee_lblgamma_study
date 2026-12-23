#!/usr/bin/env python3
"""Combine Bs and B0 card-vs-rebuilt-container closure reports.

Each input JSON is produced by
``studies/calo_designs/check_calo_container_closure.py`` on one 1k
B_s/B0 -> gamma gamma DELPHES IDEA sample.  The two samples use the same
``idea_delphes`` scenario and the same card as the input sample; the figure
shows the photon response and candidate mass for both twin peaks.

Usage:
    env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
        studies/calo_designs/check_calo_container_closure_twins.py \
        --bs-json docs/data/calo_container_closure_bs2gg_20261217.json \
        --bd-json docs/data/calo_container_closure_bd2gg_20261217.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_calo_container_closure as ccc  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def _arrays(report):
    root = report["source"]["root"]
    tree = ccc._tree(root)
    return tree.arrays(library="np")


def _rel(a, prefix):
    e = ccc._cat(a, prefix, "ph_reco_energy")
    te = ccc._cat(a, prefix, "ph_truth_energy")
    good = (te > 0) & np.isfinite(e) & np.isfinite(te)
    return (e[good] - te[good]) / te[good]


def _ang(a, prefix):
    return ccc._angular_residual_mrad(
        ccc._cat(a, prefix, "ph_reco_eta"),
        ccc._cat(a, prefix, "ph_reco_phi"),
        ccc._cat(a, prefix, "ph_truth_eta"),
        ccc._cat(a, prefix, "ph_truth_phi"),
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bs-json", default=str(
        REPO / "docs/data/calo_container_closure_bs2gg_20261217.json"))
    p.add_argument("--bd-json", default=str(
        REPO / "docs/data/calo_container_closure_bd2gg_20261217.json"))
    p.add_argument("--out", default=str(
        REPO / "docs/data/calo_container_closure_twins_20261217.json"))
    p.add_argument("--plot", default=str(
        REPO / "studies/calo_designs/figures/calo_container_closure_twins_20261217.png"))
    args = p.parse_args()

    reports = {
        "Bs2gg": json.loads(Path(args.bs_json).read_text()),
        "Bd2gg": json.loads(Path(args.bd_json).read_text()),
    }
    combined = {"samples": reports}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(combined, indent=2) + "\n")

    fig, axes = plt.subplots(2, 3, figsize=(13.2, 7.6))
    for row, (label, report) in enumerate(reports.items()):
        a = _arrays(report)
        name = "idea_delphes"
        rn, re = _rel(a, "nom"), _rel(a, f"emu_{name}")
        an, ae = _ang(a, "nom"), _ang(a, f"emu_{name}")
        cn = ccc._cat(a, "nom", "gg_mass")
        ce = ccc._cat(a, f"emu_{name}", "gg_mass")

        ax = axes[row, 0]
        bins = np.linspace(-0.08, 0.08, 41)
        ax.hist(rn, bins=bins, histtype="step", lw=1.6, color="#1f77b4",
                label=f"card (N={rn.size})")
        ax.hist(re, bins=bins, histtype="step", lw=1.6, color="#d62728",
                label=f"rebuilt (N={re.size})")
        ax.set_xlabel("(E_reco − E_truth) / E_truth")
        ax.set_ylabel(f"{label} selected photons")
        ax.set_title(f"{label}: photon energy response")
        ax.legend(fontsize=7, frameon=False)

        ax = axes[row, 1]
        abins = np.linspace(0, max(30.0,
                                   np.quantile(np.concatenate([an, ae]), 0.99)
                                   if an.size and ae.size else 30.0), 41)
        ax.hist(an, bins=abins, histtype="step", lw=1.6, color="#1f77b4",
                label=f"card (N={an.size})")
        ax.hist(ae, bins=abins, histtype="step", lw=1.6, color="#d62728",
                label=f"rebuilt (N={ae.size})")
        ax.set_xlabel("Angular residual [mrad]")
        ax.set_ylabel("Selected photons")
        ax.set_title(f"{label}: photon angular response")
        ax.legend(fontsize=7, frameon=False)

        ax = axes[row, 2]
        mbins = np.linspace(4.0, 6.5, 26)
        ax.hist(cn, bins=mbins, histtype="step", lw=1.6, color="#1f77b4",
                label=f"card (N={cn.size})")
        ax.hist(ce, bins=mbins, histtype="step", lw=1.6, color="#d62728",
                label=f"rebuilt (N={ce.size})")
        ax.set_xlabel("m(γγ) [GeV]")
        ax.set_ylabel("Candidate pairs")
        ax.set_title(f"{label}: candidate mass (broad window)")
        ax.legend(fontsize=7, frameon=False)

    fig.tight_layout()
    plot = Path(args.plot)
    plot.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(plot, dpi=170)
    plt.close(fig)
    print(f"wrote {out}")
    print(f"wrote {plot}")


if __name__ == "__main__":
    main()
