#!/usr/bin/env python3
"""Fake B(s) -> mu mu gamma candidates in the central Z -> bb campaign (loose Stage-1 selection).

Reads every finished chunk of bs2mumugamma_zbb_full_20261129 (config/studies/bs2mumugamma_zbb_full_20261129.yaml),
sums eventsProcessed and counts candidates in 4.5-6.5 GeV, in +-100 MeV around m(Bs) and m(B0), and
truth-matched ones (genuine B -> mu mu gamma in inclusive Zbb). Writes a JSON summary.
"""
import glob
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

D = "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/bsmumugamma/outputs/studies/bs2mumugamma_zbb_full_20261129/stage1/zbb"
MBS, MB0 = 5.36693, 5.27966
EDGES = np.arange(4.5, 6.5001, 0.1)


def one(p):
    with uproot.open(p) as f:
        n = int(f["eventsProcessed"].member("fVal")) if hasattr(f["eventsProcessed"], "member") else int(f["eventsProcessed"].values()[0])
        a = f["events"].arrays(["bs_mass", "bs_truth_matched"])
    m = ak.to_numpy(ak.flatten(a.bs_mass)); tm = ak.to_numpy(ak.flatten(a.bs_truth_matched))
    return n, np.histogram(m, EDGES)[0], int(np.sum(np.abs(m - MBS) < 0.1)), int(np.sum(np.abs(m - MB0) < 0.1)), int(np.sum(tm == 1)), len(a)


def main():
    files = sorted(glob.glob(f"{D}/*.root"))
    with ProcessPoolExecutor(24) as ex:
        res = list(ex.map(one, files, chunksize=8))
    n = sum(r[0] for r in res); h = np.sum([r[1] for r in res], axis=0)
    out = {"chunks": len(files), "chunks_total": 2199, "events_processed": n, "events_with_candidate": sum(r[5] for r in res),
           "fake_candidates_4p5_6p5": int(h.sum()), "per_100mev_4p5_6p5": h.tolist(),
           "in_bs_window_pm100": sum(r[2] for r in res), "in_b0_window_pm100": sum(r[3] for r in res),
           "truth_matched": sum(r[4] for r in res)}
    out["rate_per_zbb_event"] = out["fake_candidates_4p5_6p5"] / n
    nzbb = 6e12 * 0.15
    out["tera_z_scaled"] = {"N_Zbb": nzbb, "in_bs_window_pm100": out["in_bs_window_pm100"] / n * nzbb,
                            "per_100mev_at_bs": out["in_bs_window_pm100"] / n * nzbb / 2.}
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "per_100mev_4p5_6p5"}, indent=1))


if __name__ == "__main__" and not (len(sys.argv) > 2 and sys.argv[2] == "--plot"):
    main()


def plot(summary_json, out_png):
    """Fake-candidate spectrum from the JSON summary (no file access)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "presentations/v5_sensitivity_talk_20261007/plots"))
    import talk_style as ts
    import matplotlib.pyplot as plt
    s = json.loads(Path(summary_json).read_text())
    h = np.array(s["per_100mev_4p5_6p5"], float); e = EDGES
    fig, ax = plt.subplots(figsize=ts.SINGLE)
    ax.stairs(h, e, fill=True, color=ts.COLORS["zbb"], alpha=0.75, label=rf"$Z\to b\bar b$ fakes ({s['fake_candidates_4p5_6p5']:,} cand.)")
    ax.errorbar(0.5 * (e[1:] + e[:-1]), h, yerr=np.sqrt(h), fmt="none", color="black", lw=1)
    for m, lab, c in ((MBS, r"$m_{B_s}$", ts.COLORS["signal"]), (MB0, r"$m_{B^0}$", ts.COLORS["comb"])):
        ax.axvline(m, ymax=0.62, color=c, ls="--", lw=1.4, label=lab)
    ax.set(xlabel=r"$m(\mu\mu\gamma)$ [GeV]", ylabel="fake candidates / 100 MeV"); ax.set_ylim(0, None); ts.headroom(ax, 1.6)
    ax.legend(loc="upper right", bbox_to_anchor=(1, 0.86), fontsize=10)
    ts.label(ax, sub=rf"{s['events_processed'] / 1e8:.2f}$\times10^8$ Z$\to b\bar b$ ({s['chunks']}/{s['chunks_total']} chunks), loose Stage 1")
    ts.save(fig, Path(out_png).name, Path(out_png).parent)


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[2] == "--plot":
    plot(sys.argv[1], sys.argv[3])
