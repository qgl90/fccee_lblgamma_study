#!/usr/bin/env python3
"""Plot the E5 frozen-versus-constrained comparison from the recorded JSON."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
LAB = {
    "nominal": "nominal IDEA",
    "idea_delphes": "IDEA towers",
    "idea_crystal": "IDEA crystal",
    "cld": "CLD",
    "allegro": "ALLEGRO",
    "grainita": "GRAiNITA",
    "best": "best",
    "cld_ang0p8": "CLD 0.8 mrad",
    "cld_ang4": "CLD 4 mrad",
    "allegro_ang0p8": "ALLEGRO 0.8 mrad",
    "allegro_ang4": "ALLEGRO 4 mrad",
}
ORDER = ["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best",
         "cld_ang0p8", "cld_ang4", "allegro_ang0p8", "allegro_ang4"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, default=REPO / "docs/data/gg_simultaneous_fit_20261212.json")
    ap.add_argument("--out", type=Path, default=REPO / "studies/calo_designs/figures/gg_simultaneous_fit_20261212.png")
    args = ap.parse_args()
    doc = json.loads(args.input.read_text())
    rows = []
    for design in ORDER:
        key = f"{design}:0.9999" if design in ("nominal", "idea_delphes", "grainita", "best") else f"{design}:0.99995"
        sc = doc["points"][key]["scenarios"]["pi0_0p2_eta_1p0"]
        rows.append((design, sc["frozen_baseline"], sc["e5_constrained"]))

    y = np.arange(len(rows))
    fig, ax = plt.subplots(1, 2, figsize=(13.2, 6.2), sharey=True)
    for i, (design, frozen, constrained) in enumerate(rows):
        ax[0].plot([frozen["Z_B0"], constrained["Z_B0"]], [i, i], color="#9aa7b4", lw=1.2, zorder=1)
        ax[0].scatter(frozen["Z_B0"], i, color="#0053a1", s=34, label="frozen" if i == 0 else None, zorder=3)
        ax[0].scatter(constrained["Z_B0"], i, color="#d1495b", s=34, marker="s", label="E5 constrained" if i == 0 else None, zorder=3)
        ax[1].plot([100 * frozen["rel_precision"]["Bs"], 100 * constrained["rel_precision"]["Bs"]], [i, i], color="#9aa7b4", lw=1.2, zorder=1)
        ax[1].scatter(100 * frozen["rel_precision"]["Bs"], i, color="#0053a1", s=34, zorder=3)
        ax[1].scatter(100 * constrained["rel_precision"]["Bs"], i, color="#d1495b", s=34, marker="s", zorder=3)
    ax[0].axvline(5.0, color="#444", ls="--", lw=1)
    ax[0].text(5.05, 0.15, "5 sigma", fontsize=8, color="#444", va="top")
    ax[0].set_xlabel("expected Asimov $Z(B^0)$")
    ax[0].set_title("B$^0$ discovery significance")
    ax[0].legend(frameon=False, fontsize=8, loc="lower right")
    ax[1].set_xlabel(r"$\sigma(B_s)/B_s$ [%]")
    ax[1].set_title("B$_s$ relative precision")
    ax[0].set_yticks(y)
    ax[0].set_yticklabels([f"{LAB[d]}" for d, *_ in rows])
    ax[0].invert_yaxis()
    for a in ax:
        a.grid(axis="x", color="#e5e5e5", lw=0.6)
        a.set_axisbelow(True)
    fig.suptitle("E5 simultaneous fit: frozen baseline versus all nuisances, $\\pi^0_0.2/\\eta_1.0$ veto", fontsize=11)
    fig.tight_layout()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=180)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
