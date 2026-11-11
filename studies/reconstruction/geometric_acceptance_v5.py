#!/usr/bin/env python3
"""Generator-level geometric acceptance of Lb -> Lambda(p pi) gamma for the IDEA card.

On the generated direct decays of one Stage-0 EDM4hep chunk, using the card's
acceptance definitions (cards/card_IDEA.tcl):
  tracks   p and pi: pT >= 0.1 GeV and |eta| <= 2.56 (ChargedHadronTrackingEfficiency)
  photon   E >= 2 GeV and |eta| <= 3 (PhotonEfficiency)
  volume   Lambda decay vertex inside the drift chamber, R_xy <= 2.02 m, |z| <= 2.125 m
           (DCHRMAX, DCHZMAX)
Cumulative fractions per generated decay; this is a geometric ceiling, before
reconstruction and selection (the Stage-1 cutflow reports the reconstructed
fractions on the same events).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import uproot

from check_charge_efficiency import generated_chains

F = ["Particle/Particle." + n for n in ("momentum.x", "momentum.y", "momentum.z", "mass", "vertex.x", "vertex.y", "vertex.z")]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mc", type=Path, required=True)
    ap.add_argument("--events", type=int, default=10000)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    chains = generated_chains(args.mc, args.events)
    with uproot.open(str(args.mc), handler=uproot.source.file.MemmapSource) as f:
        a = f["events"].arrays(F, entry_stop=args.events, library="np")
    px, py, pz, m, vx, vy, vz = (a[k] for k in F)
    rows = []
    for ev, cl in enumerate(chains):
        for c in cl:
            def kin(i):
                pt = np.hypot(px[ev][i], py[ev][i]); p = np.hypot(pt, pz[ev][i])
                return pt, np.arcsinh(pz[ev][i] / pt) if pt > 0 else np.inf, np.sqrt(p * p + m[ev][i] ** 2)
            ptp, etap, _ = kin(c["proton"]); ptpi, etapi, _ = kin(c["pion"])
            g = c["photons"][0]; _, etag, eg = kin(g)
            pr = c["proton"]
            rxy = np.hypot(vx[ev][pr], vy[ev][pr]); z = abs(vz[ev][pr])
            rows.append((ptp, etap, ptpi, etapi, eg, etag, rxy, z))
    r = np.array(rows)
    tracks = (r[:, 0] >= 0.1) & (np.abs(r[:, 1]) <= 2.56) & (r[:, 2] >= 0.1) & (np.abs(r[:, 3]) <= 2.56)
    photon = (r[:, 4] >= 2.0) & (np.abs(r[:, 5]) <= 3.0)
    volume = (r[:, 6] <= 2020.) & (r[:, 7] <= 2125.)
    n = len(r)
    steps = {"generated": n, "p and pi in tracking acceptance": int(tracks.sum()),
             "+ photon in acceptance": int((tracks & photon).sum()),
             "+ Lambda decays inside the drift chamber": int((tracks & photon & volume).sum())}
    marg = {"tracks": float(tracks.mean()), "photon": float(photon.mean()), "volume": float(volume.mean())}
    out = {"mc": str(args.mc), "decays": n, "cumulative": steps,
           "cumulative_fraction": {k: v / n for k, v in steps.items()}, "marginal_fraction": marg,
           "lambda_decay_rxy_quantiles_mm": np.quantile(r[:, 6], [.25, .5, .75, .9]).tolist()}
    args.output.write_text(json.dumps(out, indent=1) + "\n")
    for k, v in steps.items():
        print(f"{k:45s} {v:6d}  {100 * v / n:5.1f}%")
    print("marginal:", {k: round(100 * v, 1) for k, v in marg.items()})


if __name__ == "__main__":
    main()
