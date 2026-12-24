#!/usr/bin/env python3
"""Tera-Z mass fits to separate forced Bd/Bs v3 calorimeter templates."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from kstar_calo_likelihood import CaloSpectrum
from kstar_calo_templates import read_signal
from kstar_mass_fit import BD_MASS, BS_MASS, REPO
from kstar_teraz_projection import deviance_residual, undetectable_leakage


DETECTORS = Path("config/calo_designs_v3.json")
BASELINE = Path("docs/data/kstar_teraz_projection.json")
STUDY = Path("config/studies/sig_v5_calo_v3_kst.yaml")
RECO = (Path("config/bkstgamma_reco_v5_mva_calo_v3.json"), Path("config/bs2kstgamma_reco_v5_mva_calo_v3.json"))
LABEL = {"nominal": "IDEA nominal", "idea_delphes": "IDEA towers (emulated)", "idea_crystal": "IDEA crystal",
         "cld": "CLD", "allegro": "ALLEGRO", "grainita": "GRAiNITA", "best": "Best-case R&D"}


def scenario(counts, yields, backgrounds, edges):
    centers = (edges[1:] + edges[:-1]) / 2
    u = 2 * (centers - centers.mean()) / (edges[-1] - edges[0])
    model = CaloSpectrum(counts, yields, *backgrounds, u)
    fixed = model.sensitivity(float_shapes=False)
    floating = model.sensitivity(float_shapes=True)
    # Explicitly construct a valid null spectrum whose change is all in Bd.
    # It supplies an upper bound on q0 from the auxiliary shape MC alone.
    nd, ns = yields[:2]
    fraction, fake_bd = undetectable_leakage(nd, ns, *model.signal)
    aux = deviance_residual(model.counts[0], model.mc[0] * fake_bd / (nd + ns))
    alias_deviance = float(aux @ aux)
    if floating["q0"] > min(fixed["q0"], alias_deviance) + 1e-4:
        raise RuntimeError("null fit exceeds a feasible profile point")
    # Check for a second visible maximum, independently of fit significance.
    data = model.data
    maxima = np.flatnonzero((data[1:-1] > data[:-2]) & (data[1:-1] > data[2:])) + 1
    bs_near = abs(centers[maxima] - BS_MASS) < (BS_MASS - BD_MASS)/2
    fractions = model.components[1] / data
    return {"fixed_shapes": fixed, "floating_shapes_with_mc_only": floating,
            "bs_window_has_local_maximum": bool(bs_near.any()), "total_spectrum_local_maxima_gev": centers[maxima].tolist(),
            "maximum_bs_fraction_in_a_bin": float(fractions.max()), "maximum_bs_fraction_mass_gev": centers[fractions.argmax()],
            "bd_signal_like_fraction_for_exact_mass_degeneracy": fraction, "aux_only_null_deviance_upper_bound": alias_deviance,
            "component_bins": dict(zip(("bd", "bs", "continuum", "phi_like"), model.components.tolist(), strict=True))}


def rebin(values):
    return values.reshape(*values.shape[:-1], -1, 2).sum(axis=-1)


def plot(results, edges, path, *, linear=False):
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(2, 3, figsize=(12, 6.7), sharex=True, sharey=True, layout="constrained")
    for ax, d in zip(axs.flat, ("nominal", "idea_crystal", "cld", "allegro", "grainita", "best"), strict=True):
        row = results[d]["primary"]
        bd, bs, smooth, phi = (np.array(row["component_bins"][k]) for k in ("bd", "bs", "continuum", "phi_like"))
        ax.stairs(bd + bs + smooth + phi, edges, label="Total", color="#222222")
        ax.stairs(bd, edges, label=r"$B^0$", color="#31568e")
        ax.stairs(bs, edges, label=r"$B_s$", color="#ac4c21")
        ax.stairs(smooth + phi, edges, label="Background proxy", color="#626262", linestyle="--")
        for m in (BD_MASS, BS_MASS):
            ax.axvline(m, color="#888888", lw=.8, linestyle=":")
        ax.set_title(LABEL[d])
        if linear:
            ax.set_ylim(bottom=0)
        else:
            ax.set_yscale("log")
        floated = row["floating_shapes_with_mc_only"]["sqrt_q0"]
        ax.text(.96, .25, rf"$\sqrt{{q_{{0,A}}}}={floated:.1f}$" + "\nMC shapes profiled",
                transform=ax.transAxes, ha="right", fontsize=9)
    axs[0, 0].legend(loc="upper left" if linear else "lower left", frameon=False, fontsize=8)
    fig.suptitle(r"$10^{12}$ Z decays: $B^0, B_s\to K\pi\gamma$ under v3 ECAL hypotheses")
    fig.supxlabel(r"$m(K\pi\gamma)$ [GeV]"); fig.supylabel("Expected entries per 20 MeV")
    fig.savefig(path)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage1", type=Path, default=REPO / "outputs/studies/sig_v5_calo_v3_kst/stage1")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--figure", type=Path, required=True)
    args = ap.parse_args()
    config = json.loads((REPO / DETECTORS).read_bytes())
    design_names = ["nominal", *(d["name"] for d in config["designs"])]
    archive = json.loads((REPO / BASELINE).read_bytes())
    edges = np.asarray(archive["edges_gev"])
    exposure, = (s for s in archive["scenarios"] if s["normalization"]["n_z"] == 10**12)
    n = exposure["normalization"]
    yields = [n[k] for k in ("bd_selected_once", "bs_selected_proxy", "continuum_proxy", "phi_like_proxy")]
    bkg = np.asarray([exposure["component_bins"][k] for k in ("smooth", "phi")]) / np.array(yields[2:])[:, None]
    sample = {s: read_signal(args.stage1/s, design_names, edges) for s in ("bd2kstgamma", "bs2kstgamma")}
    results = {}
    for d in design_names:
        counts = np.asarray([s["counts"][d] for s in sample.values()])
        results[d] = {"primary": scenario(counts, yields, bkg, edges),
                      "coarse_binning": scenario(rebin(counts), yields, rebin(bkg), edges[::2])}
        print(f"{d}: sqrt(q0) fixed={results[d]['primary']['fixed_shapes']['sqrt_q0']:.2f}, "
              f"MC-profiled={results[d]['primary']['floating_shapes_with_mc_only']['sqrt_q0']:.2f}", flush=True)
    payload = {"scope": "Conditional shape comparison only, not a sensitivity at a validated selection. Separate forced Stage-1 Bd/Bs shapes, ranked without truth, labelled afterwards. No calorimeter-specific selected backgrounds or BDT efficiencies. One physical Bd rate, with only its exclusive-route response predicted for all variants. No overlaid generator-inclusive route or separate inclusive rate.",
               "normalization": n, "yields_bd_bs_continuum_phi_like": yields, "edges_gev": edges.tolist(),
               "coarse_edges_gev": edges[::2].tolist(), "stage1_directory": str(args.stage1), "stage1_samples": sample,
               "source_sha256": {str(p): hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in (DETECTORS, BASELINE, STUDY, *RECO)},
               "designs": results}
    args.out.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n")
    plot(results, edges, args.figure)


if __name__ == "__main__":
    main()
