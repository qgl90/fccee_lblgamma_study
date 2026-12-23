#!/usr/bin/env python3
"""Evaluate the proposed B2gg rectangular preselection on bounded Stage1 tuples.

Reads the frozen config/gg_preselection_v1.json and the six-design frozen
calorimeter table, evaluates the candidate/event retention on a bounded slice
of the existing all-flavour Stage1 samples (nominal MVA features; design mass
columns gg_mass_calo_<design>), and writes a reproducible JSON + figure.

This is a preselection review artifact, not a physics reach fit. The bounded
sample uses the previously stored Stage1 outputs; the clean container-emulated
Stage1 path must re-evaluate the same cut definition on its 1k validation
sample before a production rerun.
"""
import argparse
import json
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

DEFAULT_BASE = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies")
FEATURES = [
    "gg_mass", "gg_truth_matched",
    "gg_photon1_energy", "gg_photon2_energy", "gg_opening_angle",
    "gg_mva_delta_e", "gg_mva_iso_g1_all_e", "gg_mva_iso_g2_all_e",
    "gg_ft_B_other",
]


def _files(path, n):
    return sorted(Path(path).glob("chunk_*.root"))[:int(n)]


def _load(files, designs):
    cols = FEATURES + [f"gg_mass_calo_{d}" for d in designs]
    parts = []
    for f in files:
        with uproot.open(f) as u:
            parts.append(u["events"].arrays(cols, library="ak"))
    if not parts:
        return None
    return ak.concatenate(parts)


def _flat(arr, col):
    return ak.to_numpy(ak.flatten(arr[col]))


def _eval_sample(arr, design, cfg, tag_variant=False):
    cuts = dict(cfg["cuts"])
    if tag_variant:
        cuts.update(cfg.get("optional_tag_variant", {}))
    mw = cfg["mass_window_gev"]
    lo, hi = mw.get("by_design", {}).get(design, mw["default"])
    mass = _flat(arr, f"gg_mass_calo_{design}")
    mask = (mass >= lo) & (mass <= hi)
    for col, op, key in [
        ("gg_photon1_energy", ">=", "photon1_energy_min_gev"),
        ("gg_photon2_energy", ">=", "photon2_energy_min_gev"),
        ("gg_opening_angle", "<=", "opening_angle_max_rad"),
        ("gg_mva_delta_e", ">=", "delta_e_min_gev"),
        ("gg_mva_iso_g1_all_e", "<=", "iso_g1_all_e_max_gev"),
        ("gg_mva_iso_g2_all_e", "<=", "iso_g2_all_e_max_gev"),
        ("gg_ft_B_other", ">=", "ft_B_other_min"),
    ]:
        if key not in cuts:
            continue
        x = _flat(arr, col)
        mask &= (x >= float(cuts[key])) if op == ">=" else (x <= float(cuts[key]))
    n_ev = len(arr)
    n_cand = ak.to_numpy(ak.num(arr["gg_mass"]))
    ev_pass = (np.add.reduceat(mask.astype(np.int64),
                              np.r_[0, np.cumsum(n_cand)[:-1]]) > 0
               if n_ev else np.zeros(0, bool))
    tm = _flat(arr, "gg_truth_matched") == 1
    return {
        "events": int(n_ev),
        "candidates": int(len(mask)),
        "truth_matched": int(tm.sum()),
        "candidate_pass": int(mask.sum()),
        "truth_matched_pass": int((mask & tm).sum()),
        "event_pass": int(ev_pass.sum()),
        "candidate_efficiency": float(mask.mean()) if len(mask) else None,
        "event_efficiency": float(ev_pass.mean()) if n_ev else None,
        "truth_matched_efficiency": (float((mask & tm).sum() / tm.sum())
                                     if tm.sum() else None),
    }


def _plot(out, fig_path, designs):
    labels = []
    vals = []
    for d in designs:
        s = out["designs"][d]["baseline"]["bd2gammagamma"]
        z = out["designs"][d]["baseline"]["zbb"]
        labels.append(d)
        vals.append((s["truth_matched_efficiency"] * 100,
                     z["candidate_efficiency"] * 100))
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    w = 0.38
    ax.bar(x - w / 2, [v[0] for v in vals], w, label="B0->γγ signal retention (%)")
    ax.bar(x + w / 2, [v[1] for v in vals], w, label="Z->bb candidate retention (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=20, ha="right")
    ax.set_ylabel("retention (%)")
    ax.set_title("Proposed B2gg rectangular preselection (bounded existing Stage1)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=Path, default=Path("config/gg_preselection_v1.json"))
    ap.add_argument("--design-table", type=Path,
                    default=Path("config/gg_calo_designs_frozen_20261218.json"))
    ap.add_argument("--base", type=Path, default=DEFAULT_BASE)
    ap.add_argument("--signal-chunks", type=int, default=5)
    ap.add_argument("--zbb-chunks", type=int, default=50)
    ap.add_argument("--zqq-chunks", type=int, default=10)
    ap.add_argument("--out", type=Path,
                    default=Path("docs/data/gg_preselection_20261218.json"))
    ap.add_argument("--fig", type=Path,
                    default=Path("studies/calo_designs/figures/gg_preselection_20261218.png"))
    a = ap.parse_args()
    cfg = json.loads(a.config.read_text())
    table = json.loads(a.design_table.read_text())
    designs = [d["name"] for d in table["designs"]]
    samples = {}
    for mode in ("bd2gammagamma", "bs2gammagamma"):
        fs = _files(a.base / "sig_v5_calo_v3_gg/stage1" / mode, a.signal_chunks)
        samples[mode] = _load(fs, designs)
    for flavour in ("zbb", "zcc", "zss", "zud"):
        if flavour == "zbb":
            fs = _files(a.base / "zbb_v5_mva_gg/stage1/zbb", a.zbb_chunks)
        else:
            fs = _files(a.base / "zqq_v5_gg/stage1" / flavour, a.zqq_chunks)
        samples[flavour] = _load(fs, designs)
    out = {
        "schema_version": 1,
        "name": "gg_preselection_20261218",
        "status": "proposed_for_PI_review",
        "config": str(a.config),
        "design_table": str(a.design_table),
        "inputs": {
            "base": str(a.base),
            "signal_chunks": a.signal_chunks,
            "zbb_chunks": a.zbb_chunks,
            "zqq_chunks": a.zqq_chunks,
            "caveat": "Existing Stage1 all-flavour samples; nominal MVA features and gg_mass_calo_<design> columns. Bounded slices, not the full campaign; container-emulated per-design features must be rechecked on the 1k validation sample.",
        },
        "samples": {
            k: {"events": int(len(v)) if v is not None else 0,
                "candidates": int(ak.sum(ak.num(v["gg_mass"]))) if v is not None else 0}
            for k, v in samples.items()
        },
        "designs": {},
    }
    for d in designs:
        row = {}
        for variant, tagged in (("baseline", False), ("tagged_ftB_0p1", True)):
            row[variant] = {
                k: _eval_sample(v, d, cfg, tag_variant=tagged)
                for k, v in samples.items() if v is not None
            }
        out["designs"][d] = row
    # Keep the plot on the frozen six primary designs, not the systematic bands.
    _plot(out, a.fig, designs)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"out": str(a.out), "fig": str(a.fig),
                      "designs": designs,
                      "signal": out["designs"][designs[0]]["baseline"]["bd2gammagamma"]["truth_matched_efficiency"],
                      "zbb": out["designs"][designs[0]]["baseline"]["zbb"]["candidate_efficiency"]}))


if __name__ == "__main__":
    main()
