#!/usr/bin/env python3
"""Generated Lambda decay radius of v5 signal decays after the main cutflow stages.

Joins the generated direct Lb -> Lambda(p pi) gamma chains of an EDM4hep file
with the per-event, per-charge flags of lb2lambda_gamma_cutflow_v5.py. The Lambda
decay point is the generated production vertex of its proton. Truth is a label
only; the denominators are generated decays.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import uproot

from check_charge_efficiency import generated_chains

plt.style.use(hep.style.LHCb2)
plt.rcParams.update({"font.size": 11, "axes.labelsize": 13, "axes.titlesize": 13,
                     "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 10})
STAGES = [("generated", "Generated", "0.6"),
          ("both_tracks", "Both tracks + reco photon", "#177cab"),
          ("vertex_fit_valid", "Valid Λ0 vertex fit", "#8064a2"),
          ("vertex_chi2", "SV χ² ≤ 9", "#d97931"),
          ("lb_energy", "Final v5 Stage 1 + E(Λb) ≥ 10.5 GeV", "#c0392b")]
VERTEX = [f"Particle/Particle.vertex.{c}" for c in "xyz"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mc", type=Path, required=True)
    ap.add_argument("--cutflow", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cut = uproot.open(args.cutflow)["events"].arrays(library="np")
    n = len(cut["event_entry"])
    if not np.array_equal(cut["event_entry"], np.arange(n)):
        raise ValueError("cutflow rows are not the first input events in order")
    chains = generated_chains(args.mc, n)
    with uproot.open(str(args.mc), handler=uproot.source.file.MemmapSource) as root:
        vtx = root["events"].arrays(VERTEX, entry_stop=n, library="np")
    rows = []
    for ev, event_chains in enumerate(chains):
        for ch in event_chains:
            x, y, z = (vtx[name][ev][ch["proton"]] for name in VERTEX)
            prefix = "positive_" if ch["sign"] > 0 else "negative_"
            flags = {"generated": True,
                     "both_tracks": None,  # filled below from the audit definition
                     "vertex_fit_valid": bool(cut[prefix + "vertex_fit_valid"][ev]),
                     "vertex_chi2": bool(cut[prefix + "vertex_chi2"][ev]),
                     "lb_energy": bool(cut[prefix + "lb_energy"][ev])}
            # raw_truth_candidate = both tracks and a reconstructed direct photon;
            # the photon is lost in < 1% of decays (audit), so it stands in for
            # the two-track stage on this plot.
            flags["both_tracks"] = bool(cut[prefix + "raw_truth_candidate"][ev])
            rows.append((np.hypot(x, y), np.sqrt(x * x + y * y + z * z), flags))
    rxy = np.array([r[0] for r in rows])
    r3 = np.array([r[1] for r in rows])
    bins = np.geomspace(1., 5000., 31)
    summary = {"generated_decays": len(rows), "events": n, "bins_mm": bins.tolist(), "stages": {}}
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(9.5, 7.5), sharex=True,
                                  gridspec_kw={"height_ratios": [3, 2]})
    gen, _ = np.histogram(r3, bins)
    centers = np.sqrt(bins[1:] * bins[:-1])
    for key, label, color in STAGES:
        mask = np.array([r[2][key] for r in rows])
        h, _ = np.histogram(r3[mask], bins)
        ax.stairs(h, bins, color=color, linewidth=1.8, label=f"{label} ({mask.sum()})")
        if key != "generated":
            eff = np.divide(h, gen, out=np.full(len(h), np.nan), where=gen > 0)
            ax2.plot(centers, eff, "o-", color=color, markersize=3.5, linewidth=1.2)
        summary["stages"][key] = {"label": label, "decays": int(mask.sum()), "per_bin": h.tolist()}
    # Main radii fractions for the slide text.
    final = np.array([r[2]["lb_energy"] for r in rows])
    tracks = np.array([r[2]["both_tracks"] for r in rows])
    for lo, hi in ((0, 500), (500, 1000), (1000, 2000), (2000, 1e9)):
        sel = (r3 >= lo) & (r3 < hi)
        summary.setdefault("radius_slices_mm", []).append({
            "r3d_range_mm": [lo, hi], "generated": int(sel.sum()),
            "both_tracks": int((sel & tracks).sum()), "final": int((sel & final).sum())})
    ax.set(xscale="log", ylabel="Generated decays / bin",
           title="v5 signal losses vs. generated Λ0 decay distance")
    ax.legend(frameon=False, loc="upper left")
    ax2.set(xscale="log", xlabel="Generated PV→Λ0 decay distance |r| [mm]",
            ylabel="Fraction of generated", ylim=(0, 1.05))
    ax2.grid(alpha=.25)
    fig.tight_layout()
    fig.savefig(args.output_dir / "signal_losses_vs_lambda_decay_distance.png", dpi=160)
    (args.output_dir / "signal_losses_vs_lambda_decay_distance.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary["radius_slices_mm"], indent=1))
    print("median generated |r| [mm]:", float(np.median(r3)), " median Rxy:", float(np.median(rxy)))


if __name__ == "__main__":
    main()
