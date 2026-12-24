#!/usr/bin/env python3
"""Apply an explicit b tag to the frozen best-design tight tail, before the π⁰/η veto."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd
from scipy.stats import beta
import uproot

SCORE = 0.9999
MASS = (4.6, 6.0)
SEED = 20261211
THRESHOLDS = (0.1, 0.5, 0.8)
TAGS = ("gg_ft_B_other", "gg_ft_B_associated")
CAMPAIGNS = {
    "signal": "sig_v5_calo_v3_gg",
    "zbb_soft": "zbb_v5_bdt_gg",
    "zbb_slice": "zbb_v5_mva_gg",
    "zqq": "zqq_v5_gg",
}
SIGNALS = ("bd2gammagamma", "bs2gammagamma")


def cohort(cache, *, signal_size, z_size, zud_max):
    cols = ["kind", "sample", "file", "event", "score", "mass_nominal", "mass_best", "truth"]
    frame = pd.read_parquet(cache, columns=cols)
    tight = frame[frame.score > SCORE]
    selected = {}
    for name in (*SIGNALS, "zbb", "zcc", "zss", "zud"):
        rows = tight[tight["sample"] == name]
        if name in SIGNALS:
            rows = rows[(rows.truth == 1) & rows.mass_best.between(*MASS, inclusive="neither")]
            size = signal_size
        else:
            rows = rows[rows.mass_nominal.between(*MASS, inclusive="neither")]
            size = min(len(rows), zud_max) if name == "zud" else z_size
        if name != "zud" or len(rows) > size:
            rows = rows.sort_values(["file", "event", "score", "mass_nominal"]).sample(n=size, random_state=SEED)
        if rows.empty or rows.duplicated(["kind", "file", "event"]).any():
            raise ValueError(f"{name}: expected a nonempty cohort with one selected candidate per Stage 1 event")
        selected[name] = rows
    if sum(map(len, selected.values())) > 1000:
        raise ValueError("pilot must use at most 1,000 existing Stage 1 event rows")
    return selected


def read_tags(path, kind, rows):
    cols = ["gg_mass", *TAGS]
    has_score = kind in ("zqq", "zbb_soft")
    if has_score:
        cols.append("gg_bdt_score")
    if kind == "signal":
        cols += ["gg_truth_matched", "gg_mass_calo_best"]
    start, stop = int(rows.event.min()), int(rows.event.max()) + 1
    with uproot.open(path) as f:
        a = f["events"].arrays(cols, entry_start=start, entry_stop=stop)
    for r in rows.itertuples(index=False):
        row = a[int(r.event) - start]
        match = row.gg_mass == np.float32(r.mass_nominal)
        if has_score:
            match = match & (row.gg_bdt_score == np.float32(r.score))
        if kind == "signal":
            match = match & (row.gg_truth_matched == 1) & (row.gg_mass_calo_best == np.float32(r.mass_best))
        if ak.sum(match) != 1:
            raise ValueError(f"{path}, Stage 1 row {r.event}: no unique cache match")
        yield tuple(float(row[tag][match][0]) for tag in TAGS)


def threshold_counts(scores):
    values = np.asarray(scores)
    if not np.isfinite(values).all() or np.any((values < 0) | (values > 1)):
        raise ValueError("unavailable b-tag scores are not evidence of rejection")
    return {tag: [int((values[:, j] > threshold).sum()) for threshold in THRESHOLDS]
            for j, tag in enumerate(TAGS)}


def run(cache, root, *, workers, signal_size=64, z_size=32, zud_max=771):
    cohorts = cohort(cache, signal_size=signal_size, z_size=z_size, zud_max=zud_max)
    work = [(name, kind, file, rows) for name, sample in cohorts.items()
            for (kind, file), rows in sample.groupby(["kind", "file"])]

    def process(arg):
        name, kind, file, rows = arg
        path = root / CAMPAIGNS[kind] / "stage1" / name / file
        return name, list(read_tags(path, kind, rows))

    found = {name: [] for name in cohorts}
    with ThreadPoolExecutor(workers) as pool:
        for name, tags in pool.map(process, work):
            found[name].extend(tags)
    counts = {name: {"entering": len(rows), "files": int(rows.file.nunique()), **threshold_counts(found[name])}
              for name, rows in cohorts.items()}
    zud = counts["zud"]
    n, k = zud["entering"], zud["gg_ft_B_other"][1]
    bound = float(beta.ppf(0.95, k + 1, n - k)) if k < n else 1.0
    return {
        "scenario": "best_bdt0p9999_pre_veto_explicit_btag_pilot",
        "status": "diagnostic_not_frozen_selection",
        "reference": "docs/data/gg_sm_reach_20261210.json",
        "input_cache": str(cache), "stage1_root": str(root),
        "stage1_campaign_by_cache_kind": CAMPAIGNS,
        "baseline_requirements": {
            "score_gt": SCORE, "strict_mass_range_gev": MASS,
            "signal_mass_column": "mass_best", "background_mass_column": "mass_nominal",
            "signal_evaluation_label": "truth == 1", "pi0_eta_veto_applied": False,
        },
        "sampling": {
            "algorithm": "all selected zud up to cap; otherwise sort by file,event,score,mass_nominal and pandas.DataFrame.sample without replacement independently by sample",
            "random_state": SEED, "unique_stage1_event_rows": sum(map(len, cohorts.values())),
            "signal_size": signal_size, "z_size": z_size, "zud_max": zud_max,
            "event_join": "cache event is tree-row ordinal; require exactly one matching Stage 1 candidate by mass, signal truth/design mass when applicable, and BDT score where stored",
        },
        "thresholds_gt": THRESHOLDS, "columns": TAGS, "counts": counts,
        "zud_gg_ft_B_other_gt_0p5": {"one_sided_95_upper_conditional_survival": bound,
                                    "interval": f"Clopper-Pearson for {k}/{n} survivors"},
        "limitations": [
            "Conditional on the best BDT and mass selection, not the generated-event efficiency.",
            "Signal spot samples may include BDT training events; other Z-flavour spot samples do not constrain rare leakage.",
            "No direct joint veto/tag measurement or updated reach fit.",
        ],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cands", type=Path, required=True)
    p.add_argument("--stage1-root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=12)
    p.add_argument("--signal-size", type=int, default=64)
    p.add_argument("--z-size", type=int, default=32)
    p.add_argument("--zud-max", type=int, default=771)
    a = p.parse_args()
    out = run(a.cands, a.stage1_root, workers=a.workers, signal_size=a.signal_size, z_size=a.z_size, zud_max=a.zud_max)
    a.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
