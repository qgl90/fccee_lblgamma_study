#!/usr/bin/env python3
"""Does the tag of the other jet remove Z->cc, ss, uu/dd? Existing K*0 gamma tuples, candidates above the soft BDT storage cut (0.05).

  nice myenv/bin/python studies/phigamma/light_flavour_tagging.py --out docs/data/light_flavour_tagging_20261223.json
"""
import argparse
import glob
import json
from concurrent.futures import ThreadPoolExecutor

import awkward as ak
import numpy as np
import uproot

EOS = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/"
SAMPLES = {"signal": ("sig_v5_mva_kst/stage1/bs2kstgamma", 30), "zbb": ("zbb_v5_bdt_kst/stage1/zbb", 300),
           **{z: (f"zqq_v5_kst/stage1/{z}", 300) for z in ("zcc", "zss", "zud")}}


def read(path):
    t = uproot.open(path)["events"]
    if not t.num_entries:
        return None
    a = t.arrays(["bk_ft_B_other", "bk_truth_matched"])
    return [ak.to_numpy(ak.flatten(a[k])) for k in ("bk_ft_B_other", "bk_truth_matched")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = {}
    for name, (d, n) in SAMPLES.items():
        files = sorted(glob.glob(f"{EOS}{d}/*.root"))[:n]
        with ThreadPoolExecutor(8) as ex:
            parts = [x for x in ex.map(read, files) if x]
        score, matched = (np.concatenate([p[i] for p in parts]) for i in (0, 1))
        s = score[(matched == 1) == (name == "signal")]
        out[name] = {"files": len(files), "candidates": len(s), "kept": {str(c): float((s > c).mean()) for c in (.5, .9, .98)}}
        print(name, out[name])
    json.dump(out, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
