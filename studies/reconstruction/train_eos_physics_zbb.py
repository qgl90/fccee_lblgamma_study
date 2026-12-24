#!/usr/bin/env python3
"""Train a candidate BDT directly from saved physics-signal and Zbb ROOT files.

The all-raw-photon diphoton requirement is evaluated identically on the flat
signal branch and native candidate-vector Zbb branch. Truth only labels the
training classes. Zbb train/validation/test partitions contain disjoint chunks;
signal partitions contain disjoint events. No fit mass or helicity angle is an
input feature. This is a candidate-level study, not a physical-yield estimate.
"""

import argparse
import json
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path(tempfile.gettempdir()) / "lblgamma-cache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import awkward as ak
import numpy as np
import pandas as pd
import uproot
from sklearn.metrics import roc_auc_score, roc_curve
from xgboost import XGBClassifier


MASS_MIN, MASS_MAX = 4.5, 6.5
PARTICLES = ("proton", "pion", "gamma", "lambda", "lb")
KINEMATICS = tuple(f"{p}_{v}" for p in PARTICLES for v in ("p", "pt", "eta", "E"))
EXTRAS = (
    "lambda_mass", "lambda_flight_rxy", "lambda_flight_rxy_sig",
    "lambda_d0", "lambda_d0_sig", "proton_d0", "pion_d0",
    "proton_d0sig", "pion_d0sig", "lambda_vertex_chi2",
    "lambda_pv_cos", "lambda_pv_dca", "iso_R03_noLambda",
    "iso_R05_noLambda", "m_rec", "min_diphoton_mass", "lb_mass",
)
# Deliberately omit reconstructed mass, angle, full four-vectors, and the veto
# variable. Their distributions are still plotted and checked after scoring.
MODEL_FEATURES = (
    "proton_pt", "proton_eta", "pion_pt", "pion_eta",
    "gamma_E", "gamma_eta", "lambda_pt", "lambda_eta",
    "lb_pt", "lb_eta", "proton_d0sig", "pion_d0sig",
    "lambda_d0_sig", "lambda_flight_rxy", "iso_R03_noLambda", "m_rec",
)
FLAT = {
    "proton": ("proton_px", "proton_py", "proton_pz", "proton_energy"),
    "pion": ("pion_px", "pion_py", "pion_pz", "pion_energy"),
    "gamma": ("photon_px", "photon_py", "photon_pz", "photon_reco_energy"),
    "lambda": ("lambda_px", "lambda_py", "lambda_pz", "Lambda0_E"),
    "lb": ("lb_px", "lb_py", "lb_pz", "lb_energy"),
}
NATIVE = {
    "proton": ("lb_proton_px", "lb_proton_py", "lb_proton_pz", "lb_proton_energy"),
    "pion": ("lb_pion_px", "lb_pion_py", "lb_pion_pz", "lb_pion_energy"),
    "gamma": ("lb_photon_px", "lb_photon_py", "lb_photon_pz", "lb_photon_energy"),
    "lambda": ("lb_lambda_px", "lb_lambda_py", "lb_lambda_pz", "lambda_energy"),
    "lb": ("lb_px", "lb_py", "lb_pz", "lb_energy"),
}
FLAT_EXTRA = {"proton_d0sig": "proton_d0sig", "pion_d0sig": "pion_d0sig",
              "proton_d0": "proton_d0", "pion_d0": "pion_d0"}
NATIVE_EXTRA = {"proton_d0sig": "lambda_proton_d0sig",
                "pion_d0sig": "lambda_pion_d0sig",
                "proton_d0": "lb_proton_d0", "pion_d0": "lb_pion_d0"}
LAMBDA_NATIVE = {"lambda_energy", "lambda_flight_rxy", "lambda_flight_rxy_sig",
                 "lambda_d0", "lambda_d0_sig", "lambda_vertex_chi2",
                 "lambda_proton_d0sig", "lambda_pion_d0sig"}


def arr(block, branch, native, slots=None):
    value = block[branch]
    if native:
        if branch in LAMBDA_NATIVE:
            value = value[slots]
        value = ak.flatten(value, axis=1)
    return np.asarray(ak.to_numpy(value), dtype=np.float64)


def make_frame(block, native, chunk_id, diphoton_min):
    slots = block["lb_lambda_slot"] if native else None
    mapping = NATIVE if native else FLAT
    data = {}
    for particle, branches in mapping.items():
        x, y, z, energy = (arr(block, b, native, slots) for b in branches)
        pt = np.hypot(x, y)
        data.update({f"{particle}_p": np.sqrt(x*x+y*y+z*z),
                     f"{particle}_pt": pt,
                     f"{particle}_eta": np.arcsinh(np.divide(
                         z, pt, out=np.full_like(z, np.nan), where=pt>0)),
                     f"{particle}_E": energy})
    for name in EXTRAS:
        if name in ("min_diphoton_mass", "lb_mass") or name in data:
            continue
        branch = (NATIVE_EXTRA if native else FLAT_EXTRA).get(name, name)
        if native and name == "lambda_mass":
            branch = "lb_lambda_mass"
        data[name] = arr(block, branch, native, slots)
    data["lb_mass"] = arr(block, "lb_mass", native, slots)
    pair_branch = "gamma_combo_other_gamma_mass" if native else "Gamma_Combo_OtherGamma_M"
    pairs = ak.flatten(block[pair_branch], axis=1) if native else block[pair_branch]
    valid_pair = ak.where(np.isfinite(pairs), pairs, np.inf)
    min_pair = ak.fill_none(ak.min(valid_pair, axis=-1), np.inf)
    min_pair = np.asarray(ak.to_numpy(min_pair), dtype=np.float64)
    data["min_diphoton_mass"] = np.where(np.isfinite(min_pair), min_pair, np.nan)
    frame = pd.DataFrame(data)
    # The veto rejects a candidate when ANY pair has mass below the threshold.
    # An empty pair list has no offending pair and therefore passes.
    frame["diphoton_pass"] = min_pair >= diphoton_min
    frame["event_entry"] = arr(block, "event_entry", False).astype(np.int64) if not native else \
        np.asarray(ak.to_numpy(ak.flatten(ak.broadcast_arrays(block["event_entry"],
                                                          block["lb_mass"])[0], axis=1)), dtype=np.int64)
    frame["chunk_id"] = chunk_id
    frame["truth_matched"] = arr(block, "lb_truth_matched" if native else "truth_matched",
                                 native, slots).astype(np.int8)
    frame["candidate_slot"] = (np.asarray(ak.to_numpy(ak.flatten(
        ak.local_index(block["lb_mass"]), axis=1)), dtype=np.int32) if native
        else arr(block, "candidate_slot", False).astype(np.int32))
    return frame


def branches(native):
    mapping = NATIVE if native else FLAT
    required = {b for values in mapping.values() for b in values}
    required |= set(EXTRAS) - {"min_diphoton_mass", "lb_mass", "proton_d0sig",
                               "pion_d0sig", "proton_d0", "pion_d0"}
    if native:
        required.remove("lambda_mass")
        required.add("lb_lambda_mass")
    required |= set((NATIVE_EXTRA if native else FLAT_EXTRA).values())
    required |= {"lb_mass", "event_entry", "lb_truth_matched" if native else "truth_matched",
                 "gamma_combo_other_gamma_mass" if native else "Gamma_Combo_OtherGamma_M"}
    required |= {"lb_lambda_slot"} if native else {"candidate_slot"}
    return sorted(required)


def split_signal(event):
    # Integer mixing: every candidate of an event receives the same split.
    bucket = (event.astype(np.uint64) * np.uint64(11400714819323198485)) % np.uint64(10)
    return np.where(bucket < 7, "train", np.where(bucket == 7, "validation", "test"))


def split_chunk(index):
    return ("train", "validation", "test")[0 if index % 10 < 7 else
                                              1 if index % 10 == 7 else 2]


def matrix(frame):
    x = frame.loc[:, MODEL_FEATURES].astype("float32").copy()
    x = x.mask(~np.isfinite(x) | (x <= -998.))
    return x


def plot_grid(frame, features, output, title, columns=4):
    fig, axes = plt.subplots(int(np.ceil(len(features)/columns)), columns,
                             figsize=(4.1*columns, 3.15*int(np.ceil(len(features)/columns))))
    axes = np.ravel(axes)
    for ax, feature in zip(axes, features):
        values = [frame.loc[frame["class_id"] == cls, feature].to_numpy(dtype=float)
                  for cls in (1, 0)]
        valid = [x[np.isfinite(x) & (x > -998.)] for x in values]
        combined = np.concatenate(valid)
        lo, hi = np.quantile(combined, [.005, .995]) if len(combined) else (0, 1)
        if lo == hi: hi = lo + 1
        edges = np.linspace(lo, hi, 36)
        for data, label, color in zip(valid, ("Physics signal", "Inclusive Zbb"),
                                       ("#1f77b4", "#d62728")):
            hist, _ = np.histogram(data, edges)
            ax.stairs(hist/max(1, len(data)), edges, label=label, color=color, linewidth=1.4)
        ax.set(xlabel=feature.replace("_", " "), ylabel="Fraction / bin")
        ax.grid(alpha=.2)
    for ax in axes[len(features):]: ax.axis("off")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
    fig.suptitle(title)
    fig.tight_layout(rect=(0, .035, 1, .975))
    fig.savefig(output, dpi=150)
    plt.close(fig)


def plot_training(model, signal, background, output_dir, wp):
    test = pd.concat([signal.loc[signal.split == "test"],
                      background.loc[background.split == "test"]], ignore_index=True)
    y = test.class_id.to_numpy()
    scores = model.predict_proba(matrix(test))[:, 1]
    fpr, tpr, _ = roc_curve(y, scores)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.plot(tpr, 1/np.maximum(fpr, 1/max(1, np.count_nonzero(y == 0))))
    ax.set(xlabel="Signal efficiency after diphoton requirement",
           ylabel="Zbb rejection (finite-test capped)", yscale="log",
           title=f"Held-out ROC; AUC {roc_auc_score(y, scores):.4f}")
    ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(output_dir/"test_roc.png", dpi=170); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    for cls, label, color in ((1, "Physics signal", "#1f77b4"),
                              (0, "Inclusive Zbb", "#d62728")):
        z = scores[y == cls]
        ax.hist(z, np.linspace(0, 1, 51), histtype="step", color=color,
                weights=np.full(len(z), 1/max(1, len(z))), label=f"{label} ({len(z)})")
    ax.set(xlabel="BDT signal score", ylabel="Fraction / bin", yscale="log")
    ax.legend(frameon=False); fig.tight_layout(); fig.savefig(output_dir/"test_scores.png", dpi=170); plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, cls, title in zip(axes, (1, 0), ("Physics signal", "Inclusive Zbb")):
        base = y == cls
        for mask, name, style in ((base, "Before BDT", "-"),
                                  (base & (scores >= wp), "After BDT", "--")):
            vals = test.loc[mask, "lb_mass"].to_numpy()
            ax.hist(vals, np.linspace(MASS_MIN, MASS_MAX, 51), histtype="step",
                    weights=np.full(len(vals), 1/max(1, len(vals))),
                    linestyle=style, label=f"{name} ({len(vals)})")
        ax.set(xlabel="m(Lambda gamma) [GeV]", ylabel="Fraction / bin", title=title)
        ax.legend(frameon=False); ax.grid(alpha=.2)
    fig.tight_layout(); fig.savefig(output_dir/"mass_before_after_bdt.png", dpi=170); plt.close(fig)
    return test, scores


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--signal", type=Path, required=True, help="Physics MC flat candidate ROOT")
    ap.add_argument("--zbb-catalog", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--diphoton-min", type=float, default=1.0, help="Veto a candidate if any raw-photon pair mass is below this value in GeV")
    ap.add_argument("--max-zbb-chunks", type=int)
    ap.add_argument("--max-zbb-events-per-chunk", type=int)
    ap.add_argument("--max-signal-rows", type=int)
    ap.add_argument("--background-train-fraction", type=float, default=.2)
    ap.add_argument("--pilot", action="store_true", help="Limit XGBoost size for a smoke test")
    ap.add_argument("--cutflow-only", action="store_true",
                    help="Read bounded inputs and write veto counts without training")
    args = ap.parse_args()
    if not 0 < args.background_train_fraction <= 1:
        ap.error("--background-train-fraction must be in (0, 1]")
    catalog = json.loads(args.zbb_catalog.read_text())
    chunks = catalog["chunks"][:args.max_zbb_chunks]
    if len(chunks) < 10:
        ap.error("Need at least 10 chunks for independent train/validation/test")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with uproot.open(args.signal, handler=uproot.source.file.MultithreadedFileSource) as root:
        tree = root["events"]
        signal_rows = min(tree.num_entries, args.max_signal_rows or tree.num_entries)
        signal = pd.concat((make_frame(block, False, -1, args.diphoton_min)
                            for block in tree.iterate(branches(False), library="ak",
                                                      step_size=10_000, entry_stop=signal_rows)),
                           ignore_index=True)
    signal["class_id"] = np.where(signal.truth_matched == 1, 1, -1)
    signal["split"] = split_signal(signal.event_entry.to_numpy())
    signal_counts = {"pre_veto_candidates": len(signal),
                     "pre_veto_true": int((signal.class_id == 1).sum()),
                     "post_veto_true": int(((signal.class_id == 1) & signal.diphoton_pass).sum()),
                     "pre_veto_wrong": int((signal.class_id == -1).sum()),
                     "post_veto_wrong": int(((signal.class_id == -1) & signal.diphoton_pass).sum()),
                     "pre_veto_true_events": int(signal.loc[signal.class_id == 1, "event_entry"].nunique()),
                     "post_veto_true_events": int(signal.loc[(signal.class_id == 1) & signal.diphoton_pass, "event_entry"].nunique())}
    signal = signal.loc[(signal.class_id == 1) & signal.diphoton_pass].copy()
    rng = np.random.default_rng(314159)
    bg_parts = []
    bg_counts = {"root_event_rows": 0, "pre_veto_candidates": 0,
                 "post_veto_candidates": 0, "truth_matched_excluded": 0}
    split_counts = {name: {"pre_veto": 0, "post_veto": 0, "sampled": 0}
                    for name in ("train", "validation", "test")}
    for index, item in enumerate(chunks):
        split = split_chunk(index)
        with uproot.open(item["root"], handler=uproot.source.file.MultithreadedFileSource) as root:
            tree = root["events"]
            stop = min(tree.num_entries, args.max_zbb_events_per_chunk or tree.num_entries)
            bg_counts["root_event_rows"] += stop
            for block in tree.iterate(branches(True), library="ak", step_size=500,
                                      entry_stop=stop):
                frame = make_frame(block, True, index, args.diphoton_min)
                bg_counts["pre_veto_candidates"] += len(frame)
                bg_counts["truth_matched_excluded"] += int((frame.truth_matched == 1).sum())
                split_counts[split]["pre_veto"] += len(frame)
                frame = frame.loc[(frame.truth_matched != 1) & frame.diphoton_pass].copy()
                bg_counts["post_veto_candidates"] += len(frame)
                split_counts[split]["post_veto"] += len(frame)
                if split == "train" and args.background_train_fraction < 1:
                    frame = frame.loc[rng.random(len(frame)) < args.background_train_fraction].copy()
                split_counts[split]["sampled"] += len(frame)
                frame["class_id"] = 0
                frame["split"] = split
                bg_parts.append(frame)
        if (index+1) % 50 == 0 or index+1 == len(chunks):
            print(f"Read {index+1}/{len(chunks)} Zbb chunks", flush=True)
    background = pd.concat(bg_parts, ignore_index=True)
    if args.cutflow_only:
        payload = {"signal": str(args.signal), "zbb_catalog": str(args.zbb_catalog),
                   "zbb_chunks": len(chunks), "diphoton_rule":
                   f"reject if any all-raw-photon pair mass < {args.diphoton_min} GeV; empty list passes",
                   "signal_counts": signal_counts, "zbb_counts": bg_counts,
                   "zbb_split_counts": split_counts}
        (args.output_dir/"cutflow_only.json").write_text(json.dumps(payload, indent=2)+"\n")
        print(json.dumps(payload, indent=2))
        return
    train = pd.concat([signal.loc[signal.split == "train"],
                       background.loc[background.split == "train"]], ignore_index=True)
    validation = pd.concat([signal.loc[signal.split == "validation"],
                            background.loc[background.split == "validation"]], ignore_index=True)
    print(json.dumps({"signal_counts": signal_counts, "zbb_counts": bg_counts,
                      "training_counts": {str(k): int((train.class_id == k).sum()) for k in (0, 1)},
                      "validation_counts": {str(k): int((validation.class_id == k).sum()) for k in (0, 1)}},
                     indent=2), flush=True)
    if min((train.class_id == 1).sum(), (train.class_id == 0).sum(),
           (validation.class_id == 1).sum(), (validation.class_id == 0).sum()) < 10:
        raise ValueError("Too few candidates in training or validation")
    plot_grid(train, KINEMATICS, args.output_dir/"training_kinematics.png",
              "Post-veto training candidates: kinematics")
    plot_grid(train, EXTRAS, args.output_dir/"training_other_variables.png",
              "Post-veto training candidates: displacement and other variables")
    y_train = train.class_id.to_numpy()
    y_val = validation.class_id.to_numpy()
    weights = np.where(y_train == 1, len(y_train)/(2*(y_train == 1).sum()),
                       len(y_train)/(2*(y_train == 0).sum()))
    model = XGBClassifier(n_estimators=80 if args.pilot else 450, max_depth=3,
                          learning_rate=.05, min_child_weight=20 if not args.pilot else 3,
                          subsample=.8, colsample_bytree=.85, reg_lambda=8,
                          objective="binary:logistic", eval_metric="auc",
                          tree_method="hist", n_jobs=8, random_state=314159,
                          early_stopping_rounds=20 if args.pilot else 35)
    model.fit(matrix(train), y_train, sample_weight=weights,
              eval_set=[(matrix(validation), y_val)], verbose=False)
    val_scores = model.predict_proba(matrix(validation))[:, 1]
    cuts = {f"sig{int(100*eff)}": float(np.quantile(val_scores[y_val == 1], 1-eff))
            for eff in (.9, .8, .7, .5)}
    test, scores = plot_training(model, signal, background, args.output_dir, cuts["sig80"])
    test_y = test.class_id.to_numpy()
    peak = test.lb_mass.between(5.4, 5.9, inclusive="left").to_numpy()
    working_points = {}
    for name, cut in cuts.items():
        keep = scores >= cut
        working_points[name] = {
            "score": cut,
            "test_signal": int(np.count_nonzero((test_y == 1) & keep)),
            "test_signal_total": int(np.count_nonzero(test_y == 1)),
            "test_zbb": int(np.count_nonzero((test_y == 0) & keep)),
            "test_zbb_total": int(np.count_nonzero(test_y == 0)),
            "test_signal_peak": int(np.count_nonzero((test_y == 1) & keep & peak)),
            "test_zbb_peak": int(np.count_nonzero((test_y == 0) & keep & peak)),
            "test_signal_events": int(test.loc[(test_y == 1) & keep, "event_entry"].nunique()),
            "test_zbb_events": int(test.loc[(test_y == 0) & keep,
                                             ["chunk_id", "event_entry"]].drop_duplicates().shape[0]),
        }
        working_points[name]["signal_conditional_efficiency"] = \
            working_points[name]["test_signal"]/working_points[name]["test_signal_total"]
        working_points[name]["zbb_conditional_efficiency"] = \
            working_points[name]["test_zbb"]/working_points[name]["test_zbb_total"]
    model.save_model(args.output_dir/"bdt_model.json")
    gain = model.get_booster().get_score(importance_type="gain")
    feature_gain = {name: gain.get(name, gain.get(f"f{idx}", 0.))
                    for idx, name in enumerate(MODEL_FEATURES)}
    payload = {"signal": str(args.signal), "zbb_catalog": str(args.zbb_catalog),
               "zbb_chunks": len(chunks), "diphoton_rule": f"reject if any all-raw-photon pair mass < {args.diphoton_min} GeV; empty list passes",
               "signal_counts": signal_counts, "zbb_counts": bg_counts,
               "zbb_split_counts": split_counts, "background_train_fraction": args.background_train_fraction,
               "training_counts": {str(k): int((y_train == k).sum()) for k in (0, 1)},
               "validation_counts": {str(k): int((y_val == k).sum()) for k in (0, 1)},
               "test_auc": float(roc_auc_score(test_y, scores)),
               "best_iteration": int(model.best_iteration),
               "features": list(MODEL_FEATURES), "feature_gain": feature_gain,
               "working_points": working_points,
               "note": "Validation-signal thresholds; held-out Zbb chunks and signal events. Candidate counts, no physical yield normalization. Mass 5.4-5.9 GeV only diagnoses the peak."}
    (args.output_dir/"summary.json").write_text(json.dumps(payload, indent=2)+"\n")
    print(json.dumps({"signal_counts": signal_counts, "zbb_counts": bg_counts,
                      "test_auc": payload["test_auc"], "working_points": working_points}, indent=2))


if __name__ == "__main__":
    main()
