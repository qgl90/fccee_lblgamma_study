#!/usr/bin/env python3
"""Does the phi gamma BDT, trained on the reference detector, keep the same signal in other calorimeter designs?

Same generated decays in every design (whole-event emulation, Stage 1 selection v7); frozen models, cuts at the reference 90%.
  python studies/phigamma/bdt_design_dependence.py --dir DIR(<design>/stage1_v5.root) --generated 1000 --out OUT.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

from apply_phigamma_bdt import MODELS, SETS, one
from train_phigamma_bdt import M_BS

ap = argparse.ArgumentParser()
ap.add_argument("--dir", type=Path, required=True)
ap.add_argument("--generated", type=int, default=1000)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
d = {}
for p in sorted(a.dir.glob("*/stage1_v5.root")):
    x, n, _ = one((str(p), MODELS, 0))
    assert n == a.generated, (p, n)
    d[p.parent.name] = {k: v[x["truth_matched"] == 1] for k, v in x.items()}
cuts = {s: json.loads(Path(MODELS, f, "features_and_cuts.json").read_text())["cuts"]["0.9"] for s, f in SETS.items()}
ref, out = d["delphes"], {}
for name, x in d.items():
    m = x["mass"]
    r = {"selected": len(m), "width_mev": float(500 * (np.quantile(m, .84) - np.quantile(m, .16)))}
    both = np.intersect1d(x["event"], ref["event"])
    for s in SETS:
        ok = x["score_" + s] > np.take(cuts[s], x["fold"])
        okr = ref["score_" + s] > np.take(cuts[s], ref["fold"])
        A, B = set(x["event"][ok]) & set(both), set(ref["event"][okr]) & set(both)
        r[s] = {"kept_fraction": float(ok.mean()), "common_events": len(both), "gained": len(A - B), "lost": len(B - A)}
    out[name] = r
    print(f"{name:13s} selected {r['selected']} width {r['width_mev']:.0f} MeV", {s: (round(r[s]["kept_fraction"], 3), f"+{r[s]['gained']} -{r[s]['lost']}") for s in SETS})
a.out.write_text(json.dumps({"generated": a.generated, "models": MODELS, "cut": "90% signal in the reference detector", "designs": out}, indent=1) + "\n")
