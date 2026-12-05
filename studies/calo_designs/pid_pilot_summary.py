#!/usr/bin/env python3
"""Effect of the perfect-charged-PID flag (truth_pid.h) on the 1k pilots (config/studies/pid_pilot_*.yaml).

Per sample: candidates, pid_ok fraction, truth-matched candidates and their pid_ok fraction, events with a
truth-matched candidate before/after pid_ok, and non-matched candidates in 5-6 GeV before/after pid_ok.
"""
import glob
import json
import sys
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
STUDIES = {"pid_pilot_lb": ("lb", ("signal_physics", "zbb")), "pid_pilot_kst": ("bk", ("bd2kstgamma", "bs2kstgamma", "zbb")),
           "pid_pilot_mumu": ("bs", ("bs2mumugamma",))}


def main():
    out = {}
    for study, (pre, samples) in STUDIES.items():
        for s in samples:
            f = glob.glob(str(REPO / f"outputs/studies/{study}/stage1/{s}/*.root"))
            if not f:
                continue
            t = uproot.open(f[0])["events"]
            a = t.arrays([f"{pre}_pid_ok", f"{pre}_truth_matched", f"{pre}_mass"])
            ok = ak.to_numpy(ak.flatten(a[f"{pre}_pid_ok"])); tm = ak.to_numpy(ak.flatten(a[f"{pre}_truth_matched"]))
            m = ak.to_numpy(ak.flatten(a[f"{pre}_mass"])); win = (m > 5.0) & (m < 6.0)
            out[f"{study}/{s}"] = {
                "prefix": pre, "events_with_candidate": int(t.num_entries), "candidates": int(len(ok)),
                "pid_ok_fraction": float(ok.mean()) if len(ok) else None,
                "truth_matched": int((tm == 1).sum()), "pid_ok_among_truth_matched": float(ok[tm == 1].mean()) if (tm == 1).any() else None,
                "events_truth_matched": int(ak.sum(ak.any(a[f"{pre}_truth_matched"] == 1, axis=1))),
                "events_truth_matched_pid_ok": int(ak.sum(ak.any((a[f"{pre}_truth_matched"] == 1) & (a[f"{pre}_pid_ok"] == 1), axis=1))),
                "nonmatched_5_6": int((win & (tm != 1)).sum()), "nonmatched_5_6_pid_ok": int((win & (tm != 1) & (ok == 1)).sum())}
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
