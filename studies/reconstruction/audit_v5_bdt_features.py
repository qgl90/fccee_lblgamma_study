#!/usr/bin/env python3
"""Audit and save the full user-proposed v5 Stage-1 BDT feature set.

The scan uses at most ``--max-files`` files per sample, keeps direct truth-
matched candidates from the forced signal and unmatched candidates from each
inclusive Z sample, and applies the same expected-yield weights as the v5
weighted Stage-1 comparison. It ranks candidate features by their weakest
one-dimensional signal/background AUC across Zbb, Zcc, and Zss. Correlations
are diagnostics; all proposed variables remain in the pilot dataset.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import tempfile

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import uproot
from sklearn.metrics import roc_auc_score

import plot_v5_weighted_stage1_comparison as plotter

try:
    import mplhep
except ImportError:
    mplhep = None
if mplhep is not None:
    plt.style.use(mplhep.style.LHCb2)


def rdf_cpp_setup(ROOT):
    """Declare the small RVec transforms used to collect candidate features."""
    ROOT.gInterpreter.Declare(r"""
        #include <ROOT/RVec.hxx>
        #include <cmath>
        #include <cstddef>
        #include <limits>
        namespace v5Audit {
        using ROOT::VecOps::RVec;
        template <class T>
        RVec<double> select(const RVec<T>& values, const RVec<int>& truth,
                            bool matched) {
          RVec<double> out; out.reserve(values.size());
          for (std::size_t i=0; i<values.size() && i<truth.size(); ++i)
            if ((truth[i] == 1) == matched) out.push_back(double(values[i]));
          return out;
        }
        RVec<int> indices(const RVec<int>& truth, bool matched) {
          RVec<int> out; out.reserve(truth.size());
          for (std::size_t i=0; i<truth.size(); ++i)
            if ((truth[i] == 1) == matched) out.push_back(int(i));
          return out;
        }
        template <class T>
        RVec<double> slot(const RVec<T>& values, const RVec<int>& slots,
                          const RVec<int>& truth, bool matched) {
          RVec<double> out; out.reserve(slots.size());
          for (std::size_t i=0; i<slots.size() && i<truth.size(); ++i) {
            if ((truth[i] == 1) != matched) continue;
            const int j=slots[i];
            out.push_back(j >= 0 && std::size_t(j) < values.size()
                            ? double(values[j]) : -999.);
          }
          return out;
        }
        template <class T>
        RVec<double> eta(const RVec<T>& px, const RVec<T>& py,
                         const RVec<T>& pz, const RVec<int>& truth,
                         bool matched) {
          RVec<double> out; out.reserve(truth.size());
          for (std::size_t i=0; i<truth.size() && i<px.size() &&
               i<py.size() && i<pz.size(); ++i) {
            if ((truth[i] == 1) != matched) continue;
            const double pt=std::hypot(double(px[i]),double(py[i]));
            out.push_back(pt > 0. ? std::asinh(double(pz[i])/pt) : -999.);
          }
          return out;
        }
        template <class T>
        RVec<double> momentum(const RVec<T>& px, const RVec<T>& py,
                              const RVec<T>& pz, const RVec<int>& truth,
                              bool matched) {
          RVec<double> out; out.reserve(truth.size());
          for (std::size_t i=0; i<truth.size() && i<px.size() &&
               i<py.size() && i<pz.size(); ++i)
            if ((truth[i] == 1) == matched)
              out.push_back(std::sqrt(double(px[i])*px[i] +
                                      double(py[i])*py[i] +
                                      double(pz[i])*pz[i]));
          return out;
        }
        template <class A, class B>
        RVec<double> ratio(const RVec<A>& num, const RVec<B>& den,
                           const RVec<int>& truth, bool matched) {
          RVec<double> out; out.reserve(truth.size());
          for (std::size_t i=0; i<truth.size() && i<num.size() && i<den.size(); ++i) {
            if ((truth[i] == 1) != matched) continue;
            const double d=double(den[i]);
            out.push_back(d != 0. ? double(num[i])/d :
                          std::numeric_limits<double>::quiet_NaN());
          }
          return out;
        }
        template <class A, class B, class C, class D, class E>
        RVec<double> lambdaRatio(const RVec<A>& num, const RVec<B>& px,
            const RVec<C>& py, const RVec<D>& pz, const RVec<E>& mass,
            const RVec<int>& truth, bool matched) {
          RVec<double> out; out.reserve(truth.size());
          for (std::size_t i=0; i<truth.size() && i<num.size() && i<px.size() &&
               i<py.size() && i<pz.size() && i<mass.size(); ++i) {
            if ((truth[i] == 1) != matched) continue;
            const double e=std::sqrt(double(px[i])*px[i] + double(py[i])*py[i] +
                                     double(pz[i])*pz[i] + double(mass[i])*mass[i]);
            out.push_back(e > 0. ? double(num[i])/e :
                          std::numeric_limits<double>::quiet_NaN());
          }
          return out;
        }
        }
    """)


FEATURES = {
    "gamma_energy": {"branches": ["lb_photon_energy"], "label": r"$E(\gamma)$ [GeV]"},
    "gamma_eta": {"branches": ["lb_photon_px", "lb_photon_py", "lb_photon_pz"], "transform": "eta_gamma", "label": r"$\eta(\gamma)$"},
    "lb_energy": {"branches": ["lb_energy"], "label": r"$E(\Lambda_b)$ [GeV]"},
    "lb_eta": {"branches": ["lb_px", "lb_py", "lb_pz"], "transform": "eta_lb", "label": r"$\eta(\Lambda_b)$"},
    "pion_d0sig": {"branches": ["lambda_pion_d0sig", "lb_lambda_slot"], "transform": "lambda_slot", "label": r"$d_0(\pi)/\sigma$"},
    "proton_d0sig": {"branches": ["lambda_proton_d0sig", "lb_lambda_slot"], "transform": "lambda_slot", "label": r"$d_0(p)/\sigma$"},
    "lambda_d0sig_signed": {"branches": ["lambda_d0_sig", "lb_lambda_slot"], "transform": "lambda_slot", "label": r"signed $d_0(\Lambda^0)/\sigma$"},
    "lambda_flight_xyz": {"branches": ["lambda_flight_xyz", "lb_lambda_slot"], "transform": "lambda_slot", "label": r"PV--SV flight distance [mm]"},
    "lambda_p": {"branches": ["lb_lambda_px", "lb_lambda_py", "lb_lambda_pz"], "transform": "lambda_p", "label": r"$|\vec p(\Lambda^0)|$ [GeV]"},
    "deltaE": {"branches": ["deltaE"], "label": r"Candidate-side $\Delta E$ [GeV]"},
    "deltaP": {"branches": ["deltaP"], "label": r"Candidate-side $|\Delta\vec p|$ [GeV]"},
    "lambda_thrust_cos": {"branches": ["lb_lambda_thrust_cos"], "label": r"$\cos(\Lambda^0,\mathrm{thrust})$"},
    "gamma_thrust_cos": {"branches": ["lb_neutral_thrust_cos"], "label": r"$\cos(\gamma,\mathrm{thrust})$"},
    "iso_R02_all_energy_over_gamma_E": {"branches": ["iso_R02_all_energy", "lb_photon_energy"], "transform": "ratio", "label": r"photon $\Delta R(\eta,\phi)=0.20$ all activity $\sum E/E_\gamma$"},
    "iso_R02_all_n": {"branches": ["iso_R02_all_n"], "label": r"photon $\Delta R(\eta,\phi)=0.20$ all multiplicity"},
    "lambda0_iso_R02_charged_energy_over_lambda_E": {"branches": ["lambda0_iso_R02_charged_energy", "lb_lambda_px", "lb_lambda_py", "lb_lambda_pz", "lb_lambda_mass"], "transform": "lambda_ratio", "label": r"$\Lambda^0$ $\Delta R(\eta,\phi)=0.20$ charged activity $\sum E/E_{\Lambda^0}$"},
    "lambda0_iso_R02_charged_n": {"branches": ["lambda0_iso_R02_charged_n"], "label": r"$\Lambda^0$ $\Delta R(\eta,\phi)=0.20$ charged multiplicity"},
}
for tag in ("B", "C", "S", "Q", "G"):
    FEATURES[f"ft_{tag}_associated"] = {
        "branches": [f"lb_flavtag_v5_recojet_is{tag}_flavtag_v5_associated"],
        "label": f"FT {tag}-score, candidate-associated jet"}
    FEATURES[f"ft_{tag}_other"] = {
        "branches": [f"lb_flavtag_v5_recojet_is{tag}_flavtag_v5_otherjet_max"],
        "label": f"FT {tag}-score, other-jet maximum"}


def make_values(block, feature):
    spec = FEATURES[feature]
    transform = spec.get("transform")
    if transform == "lambda_slot":
        return block[spec["branches"][0]][block["lb_lambda_slot"]]
    if transform == "abs":
        return abs(block[spec["branches"][0]])
    if transform == "ratio":
        return block[spec["branches"][0]] / block["lb_photon_energy"]
    if transform == "lambda_ratio":
        p2 = (block["lb_lambda_px"]**2 + block["lb_lambda_py"]**2 +
              block["lb_lambda_pz"]**2)
        energy = np.sqrt(p2 + block["lb_lambda_mass"]**2)
        return block[spec["branches"][0]] / energy
    if transform == "eta_lb":
        return np.arcsinh(block["lb_pz"] / np.hypot(block["lb_px"], block["lb_py"]))
    if transform == "lambda_p":
        return np.sqrt(block["lb_lambda_px"]**2 + block["lb_lambda_py"]**2 +
                       block["lb_lambda_pz"]**2)
    if transform == "eta_gamma":
        return np.arcsinh(block["lb_photon_pz"] /
                          np.hypot(block["lb_photon_px"], block["lb_photon_py"]))
    if transform in {"nearest_pi0", "nearest_eta", "min_pair_mass"}:
        masses = block[spec["branches"][0]]
        valid = ak.where(np.isfinite(masses) & (masses >= 0.), masses, np.inf)
        if transform == "nearest_pi0":
            reference = plotter.OFFLINE_SELECTIONS["pi0_mass_gev"]
            return ak.fill_none(ak.min(abs(valid - reference), axis=-1), np.inf)
        if transform == "nearest_eta":
            reference = plotter.OFFLINE_SELECTIONS["eta_mass_gev"]
            return ak.fill_none(ak.min(abs(valid - reference), axis=-1), np.inf)
        return ak.fill_none(ak.min(valid, axis=-1), np.inf)
    return block[spec["branches"][0]]


def flatten_jagged(values, mask):
    selected = values[mask]
    flat = np.asarray(ak.to_numpy(ak.flatten(selected, axis=None)), dtype=np.float64)
    return flat


def weighted_corr(x, y, w):
    good = np.isfinite(x) & np.isfinite(y) & np.isfinite(w) & (w > 0)
    if np.count_nonzero(good) < 2:
        return float("nan")
    x, y, w = x[good], y[good], w[good]
    sw = w.sum()
    mx, my = np.sum(w * x) / sw, np.sum(w * y) / sw
    vx = np.sum(w * (x - mx) ** 2) / sw
    vy = np.sum(w * (y - my) ** 2) / sw
    if vx <= 0 or vy <= 0:
        return float("nan")
    return float(np.sum(w * (x - mx) * (y - my)) / sw / np.sqrt(vx * vy))


def valid_feature_mask(data, feature):
    values = data[feature].to_numpy(dtype=np.float64)
    return np.isfinite(values) & (values > -998.)


def read_sample(sample, paths, max_files, branches, candidate_weight, workers=4):
    selected_paths = paths[:max_files]
    label = 1 if sample == "signal" else 0

    def read_one(path):
        columns = {name: [] for name in FEATURES}
        columns.update({"sample": [], "label": [], "source_file": [],
                        "event_entry": [], "candidate_slot": []})
        with uproot.open(path) as root:
            processed = int(root["eventsProcessed"].value)
            tree = root["events"]
            for block in tree.iterate(expressions=branches, step_size="64 MB", library="ak"):
                keep = (block["lb_truth_matched"] == 1) if label else \
                       (block["lb_truth_matched"] != 1)
                event_entries = block["event_entry"]
                slots = ak.local_index(block["lb_mass"], axis=1)
                for feature in FEATURES:
                    flat = flatten_jagged(make_values(block, feature), keep)
                    flat[~np.isfinite(flat) | (flat <= -998.)] = np.nan
                    if feature.startswith("ft_"):
                        flat[flat == -1.] = np.nan
                    columns[feature].append(flat)
                n = int(ak.sum(ak.sum(keep, axis=1)))
                columns["sample"].append(np.full(n, sample, dtype=object))
                columns["label"].append(np.full(n, label, dtype=np.int8))
                columns["source_file"].append(np.full(n, path.name, dtype=object))
                columns["event_entry"].append(flatten_jagged(
                    ak.broadcast_arrays(event_entries, block["lb_mass"])[0], keep).astype(np.int64))
                columns["candidate_slot"].append(flatten_jagged(slots, keep).astype(np.int32))
        merged = {name: np.concatenate(pieces) if pieces else np.array([], dtype=float)
                  for name, pieces in columns.items()}
        return processed, merged

    print(f"{sample}: reading {len(selected_paths)} files with {workers} workers",
          flush=True)
    file_results = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(read_one, path) for path in selected_paths]
        for done, future in enumerate(as_completed(futures), 1):
            file_results.append(future.result())
            if done % 10 == 0 or done == len(futures):
                print(f"{sample}: {done}/{len(futures)} files", flush=True)
    processed = sum(result[0] for result in file_results)
    if processed <= 0:
        raise RuntimeError(f"No eventsProcessed denominator for {sample}")
    merged = {name: np.concatenate([result[1][name] for result in file_results])
              for name in file_results[0][1]}
    merged["weight"] = np.full(len(merged["label"]),
                               candidate_weight(processed, sample), dtype=np.float64)
    lengths = {len(value) for value in merged.values()}
    if len(lengths) != 1:
        raise RuntimeError(f"Column alignment failure in {sample}: {sorted(lengths)}")
    print(f"{sample}: eventsProcessed={processed:,}; candidates={len(merged['label']):,}; "
          f"candidate weight={candidate_weight(processed, sample):.8g}", flush=True)
    return merged, processed


def rdf_feature_expression(feature, matched):
    """Return an RVec expression with the requested truth class selected."""
    spec = FEATURES[feature]
    transform = spec.get("transform")
    truth = "true" if matched else "false"
    if transform == "lambda_slot":
        value = f"v5Audit::slot({spec['branches'][0]}, lb_lambda_slot, lb_truth_matched, {truth})"
    elif transform == "eta_gamma":
        value = "v5Audit::eta(lb_photon_px, lb_photon_py, lb_photon_pz, " \
                f"lb_truth_matched, {truth})"
    elif transform == "eta_lb":
        value = f"v5Audit::eta(lb_px, lb_py, lb_pz, lb_truth_matched, {truth})"
    elif transform == "lambda_p":
        value = "v5Audit::momentum(lb_lambda_px, lb_lambda_py, lb_lambda_pz, " \
                f"lb_truth_matched, {truth})"
    elif transform == "ratio":
        value = (f"v5Audit::ratio({spec['branches'][0]}, lb_photon_energy, "
                 f"lb_truth_matched, {truth})")
    elif transform == "lambda_ratio":
        value = (f"v5Audit::lambdaRatio({spec['branches'][0]}, lb_lambda_px, "
                 f"lb_lambda_py, lb_lambda_pz, lb_lambda_mass, "
                 f"lb_truth_matched, {truth})")
    else:
        value = f"v5Audit::select({spec['branches'][0]}, lb_truth_matched, {truth})"
    return value


def read_sample_rdataframe(ROOT, sample, paths, candidate_weight, output_dir):
    """Process each source ROOT chunk independently and write a compressed shard."""
    print(f"{sample}: reading per-file counters for {len(paths)} files", flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        file_rows = list(pool.map(plotter.read_stage1_counters, paths))
    processed = sum(row["events_processed"] for row in file_rows)
    if processed <= 0:
        raise RuntimeError(f"No eventsProcessed denominator for {sample}")
    weight = candidate_weight(processed, sample)
    print(f"{sample}: RDataFrame scan; eventsProcessed={processed:,}; "
          f"candidate weight={weight:.8g}", flush=True)

    matched = sample == "signal"
    label = 1 if matched else 0
    shard_dir = output_dir / "csv_shards" / sample
    shard_dir.mkdir(parents=True, exist_ok=True)
    pieces = []
    for file_index, (path, row) in enumerate(zip(paths, file_rows), 1):
        print(f"{sample}: RDF chunk {file_index}/{len(paths)} {path.name}", flush=True)
        source_id = f"{path.parent.name}/{path.name}"
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Could not open Stage-1 file with ROOT: {path}")
        tree = root_file.Get("events")
        if not tree:
            root_file.Close()
            raise RuntimeError(f"No events tree in {path}")
        frame = ROOT.RDataFrame(tree).Filter("lb_mass.size() > 0")
        index_name = "v5_audit_candidate_indices"
        frame = frame.Define(index_name,
                             f"v5Audit::indices(lb_truth_matched, {'true' if matched else 'false'})")
        frame = frame.Define("v5_audit_global_entry", "rdfentry_")
        feature_columns = {}
        for index, feature in enumerate(FEATURES):
            column = f"v5_audit_feature_{index}"
            frame = frame.Define(column, rdf_feature_expression(feature, matched))
            feature_columns[feature] = column
        snapshot_columns = [index_name, "v5_audit_global_entry", *feature_columns.values()]
        with tempfile.NamedTemporaryFile(prefix=f"v5_{sample}_", suffix=".root",
                                         dir="/tmp/rquaglia", delete=False) as tmp:
            snapshot_path = Path(tmp.name)
        try:
            options = ROOT.RDF.RSnapshotOptions()
            options.fMode = "RECREATE"
            frame.Snapshot("events", str(snapshot_path), snapshot_columns, options)
            part = {name: [] for name in FEATURES}
            part.update({name: [] for name in
                         ("sample", "label", "weight", "source_file",
                          "event_entry", "candidate_slot")})
            with uproot.open(snapshot_path) as snap:
                for block in snap["events"].iterate(expressions=snapshot_columns,
                                                     step_size="64 MB", library="ak"):
                    index_rows = ak.to_list(block[index_name])
                    entries = ak.to_list(block["v5_audit_global_entry"])
                    feature_rows = {feature: ak.to_list(block[column])
                                    for feature, column in feature_columns.items()}
                    for event_index, indices in enumerate(index_rows):
                        slots = np.asarray(indices, dtype=np.int32)
                        count = len(slots)
                        if not count:
                            continue
                        entry = int(entries[event_index])
                        part["sample"].extend([sample] * count)
                        part["label"].extend([label] * count)
                        part["weight"].extend([weight] * count)
                        part["source_file"].extend([source_id] * count)
                        part["event_entry"].extend([entry] * count)
                        part["candidate_slot"].extend(slots.tolist())
                        for feature in FEATURES:
                            values = np.asarray(feature_rows[feature][event_index], dtype=np.float64)
                            if len(values) != count:
                                raise RuntimeError(f"{sample}: {feature} has {len(values)} values "
                                                   f"for {count} candidates in {path}")
                            values[~np.isfinite(values) | (values <= -998.)] = np.nan
                            if feature.startswith("ft_"):
                                values[values == -1.] = np.nan
                            part[feature].extend(values.tolist())
            root_file.Close()
            part = {name: np.asarray(values, dtype=object if name in
                                     ("sample", "source_file") else None)
                    for name, values in part.items()}
            part_frame = pd.DataFrame(part)
            shard_path = shard_dir / f"{path.parent.name}__{path.stem}.csv.gz"
            part_frame.to_csv(shard_path, index=False, compression="gzip")
            pieces.append(part)
        finally:
            snapshot_path.unlink(missing_ok=True)
            if root_file:
                root_file.Close()
    merged = {name: np.concatenate([part[name] for part in pieces])
              for name in pieces[0]}
    lengths = {len(value) for value in merged.values()}
    if len(lengths) != 1:
        raise RuntimeError(f"Column alignment failure in {sample}: {sorted(lengths)}")
    print(f"{sample}: extracted {len(merged['label']):,} candidates with RDataFrame",
          flush=True)
    return merged, processed


def metrics_and_selection(frame, threshold):
    features = list(FEATURES)
    sig = frame[frame.label == 1]
    backgrounds = {name: frame[(frame.label == 0) & (frame.sample == name)]
                   for name in plotter.BG_ORDER}
    combined = frame[frame.label == 0]
    metrics = {}
    for feature in features:
        row = {"feature": feature}
        sig_ok = valid_feature_mask(sig, feature)
        sample_separations = []
        for name, bg in backgrounds.items():
            bg_ok = valid_feature_mask(bg, feature)
            if np.any(sig_ok) and np.any(bg_ok):
                row[f"auc_vs_{name}"] = float(roc_auc_score(
                    np.r_[np.ones(np.count_nonzero(sig_ok)), np.zeros(np.count_nonzero(bg_ok))],
                    np.r_[sig.loc[sig_ok, feature], bg.loc[bg_ok, feature]],
                    sample_weight=np.r_[sig.loc[sig_ok, "weight"], bg.loc[bg_ok, "weight"]]))
            else:
                row[f"auc_vs_{name}"] = float("nan")
            if np.isfinite(row[f"auc_vs_{name}"]):
                sample_separations.append(abs(row[f"auc_vs_{name}"] - 0.5))
        combined_ok = valid_feature_mask(combined, feature)
        if np.any(sig_ok) and np.any(combined_ok):
            row["auc_vs_weighted_background"] = float(roc_auc_score(
                np.r_[np.ones(np.count_nonzero(sig_ok)), np.zeros(np.count_nonzero(combined_ok))],
                np.r_[sig.loc[sig_ok, feature], combined.loc[combined_ok, feature]],
                sample_weight=np.r_[sig.loc[sig_ok, "weight"], combined.loc[combined_ok, "weight"]]))
        else:
            row["auc_vs_weighted_background"] = float("nan")
        row["worst_background_separation"] = min(sample_separations) if sample_separations else float("nan")
        row["signal_valid_fraction"] = float(np.mean(sig_ok)) if len(sig_ok) else 0.
        row["background_valid_fraction"] = float(np.mean(combined_ok)) if len(combined_ok) else 0.
        metrics[feature] = row

    corr_by_group = {"signal": {}, **{name: {} for name in plotter.BG_ORDER}}
    for group, data in [("signal", sig), *backgrounds.items()]:
        corr = pd.DataFrame(index=features, columns=features, dtype=float)
        for i, left in enumerate(features):
            for right in features[i:]:
                value = weighted_corr(data[left].to_numpy(), data[right].to_numpy(),
                                      data.weight.to_numpy()) if len(data) else float("nan")
                corr.loc[left, right] = value
                corr.loc[right, left] = value
        corr_by_group[group] = corr

    selected = list(features)
    rejected = {}
    for feature in features:
        partners = []
        for other in features:
            if feature == other:
                continue
            values = [abs(corr_by_group[group].loc[feature, other])
                      for group in corr_by_group
                      if np.isfinite(corr_by_group[group].loc[feature, other])]
            if values and max(values) >= threshold:
                partners.append((other, max(values)))
        if partners:
            rejected[feature] = partners
    return metrics, selected, rejected, corr_by_group


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-files", type=int, default=100,
                        help="Maximum input ROOT files per sample (default: 100)")
    parser.add_argument("--workers", type=int, default=4,
                        help="RDataFrame implicit-MT threads (default: 4)")
    parser.add_argument("--correlation-threshold", type=float, default=0.90)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--config", type=Path,
                        default=Path("config/stage1_v5_weighted_comparison.json"))
    for sample in plotter.DEFAULT_DIRS:
        parser.add_argument(f"--{sample}-dir", type=Path,
                            default=plotter.DEFAULT_DIRS[sample])
    args = parser.parse_args()
    if (args.max_files < 1 or args.workers < 1 or
            not 0 < args.correlation_threshold < 1):
        parser.error("--max-files and --workers must be positive; correlation "
                     "threshold must be in (0,1)")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cfg = json.loads(args.config.read_text())
    br = cfg["branching_fractions"]
    numerator = {
        "zbb": float(cfg["N_Z"]) * float(br["Zbb"]),
        "zcc": float(cfg["N_Z"]) * float(br["Zcc"]),
        "zss": float(cfg["N_Z"]) * float(br["Zss"]),
        "signal": (float(cfg["N_Z"]) * float(br["Zbb"]) * 2. *
                   float(cfg["f_Lambdab_per_b"]) *
                   float(br["Lb_to_Lambda_gamma"]) * float(br["Lambda_to_p_pi"])),
    }
    def make_weight(processed, sample):
        return numerator[sample] / processed

    paths = {name: plotter.root_files(name, getattr(args, f"{name}_dir"))[:args.max_files]
             for name in plotter.DEFAULT_DIRS}
    for name, files in paths.items():
        if not files:
            parser.error(f"No Stage-1 files found for {name}")
        print(f"[{name.upper()}] {len(files)} files (cap {args.max_files}); "
              f"first={files[0]}; last={files[-1]}", flush=True)
    with uproot.open(paths["zbb"][0]) as root:
        available = set(root["events"].keys())
    needed = {"lb_mass", "lb_truth_matched", "event_entry", "lb_lambda_slot"}
    for spec in FEATURES.values():
        needed.update(spec["branches"])
    # ETA transforms use components named in their variable definitions.
    needed.update(("lb_px", "lb_py", "lb_pz", "lb_lambda_px", "lb_lambda_py",
                   "lb_lambda_pz", "lb_lambda_mass", "lb_photon_px", "lb_photon_py",
                   "lb_photon_pz", "lb_photon_energy"))
    missing = sorted(needed - available)
    if missing:
        parser.error(f"Required v5 branches missing from Zbb schema: {missing}")
    branches = sorted(needed)
    arrays = {}
    processed_counts = {}
    try:
        import ROOT
    except ImportError as error:
        parser.error("RDataFrame audit requires PyROOT; source "
                     "external/FCCAnalyses/setup.sh first "
                     f"({error})")
    rdf_cpp_setup(ROOT)
    ROOT.EnableImplicitMT(args.workers)
    for sample in plotter.BG_ORDER + ("signal",):
        arrays[sample], processed_counts[sample] = read_sample_rdataframe(
            ROOT, sample, paths[sample], make_weight)
    combined = {key: np.concatenate([arrays[s][key] for s in plotter.BG_ORDER + ("signal",)])
                for key in arrays["signal"]}
    frame = pd.DataFrame(combined)
    metrics, selected, rejected, correlations = metrics_and_selection(
        frame, args.correlation_threshold)

    audit_rows = []
    for feature, row in metrics.items():
        corr_vals = []
        for group, matrix in correlations.items():
            for other in selected:
                if other != feature:
                    value = matrix.loc[feature, other]
                    if np.isfinite(value):
                        corr_vals.append((abs(float(value)), group, other))
        row["max_abs_corr_signal_or_any_Z"] = max(corr_vals)[0] if corr_vals else float("nan")
        row["max_corr_group"] = max(corr_vals)[1] if corr_vals else ""
        row["max_corr_with_selected"] = max(corr_vals)[2] if corr_vals else ""
        row["included_in_training_set"] = feature in selected
        row["proposed_list_order"] = selected.index(feature) + 1
        row["high_correlation_partners"] = json.dumps(rejected.get(feature, []))
        audit_rows.append(row)
    audit = pd.DataFrame(audit_rows).sort_values(
        "worst_background_separation", ascending=False)
    audit.to_csv(args.output_dir / "feature_metrics.csv", index=False)
    for group, matrix in correlations.items():
        matrix.to_csv(args.output_dir / f"correlation_{group}.csv")
    dataset = frame[[*selected, "sample", "label", "weight", "source_file",
                     "event_entry", "candidate_slot"]]
    dataset_path = args.output_dir / "v5_stage1_bdt_pilot_27features.parquet"
    try:
        dataset.to_parquet(dataset_path, index=False, compression="zstd")
    except ImportError:
        dataset_path = args.output_dir / "v5_stage1_bdt_pilot_27features.csv.gz"
        dataset.to_csv(dataset_path, index=False, compression="gzip")
    selected_json = {
        "feature_set_name": "v5_stage1_user_proposed_27_features",
        "features": selected,
        "candidate_features_audited": list(FEATURES),
        "correlation_threshold": args.correlation_threshold,
        "selection_rule": "No feature pruning: all user-proposed variables are retained. AUC ranking and correlations are diagnostic only.",
        "high_correlation_pairs_are_diagnostic_only": True,
        "dataset_path": str(dataset_path),
        "pT_features_excluded": True,
        "variables_include_stage1_selected_masses": True,
        "samples": {s: {"files": len(paths[s]), "eventsProcessed": processed_counts[s],
                        "candidates": len(arrays[s]["label"])}
                    for s in arrays},
        "normalization": cfg,
        "weights_per_candidate": {s: float(arrays[s]["weight"][0]) if len(arrays[s]["weight"]) else None
                                  for s in arrays},
        "note": "Exploratory single-variable ranking and correlation audit only; final BDT requires source-disjoint train/test splits and full-sample normalization. Signal/BKG weights follow the Stage-1 weighted comparison, normalized using each bounded sample's own eventsProcessed denominator.",
    }
    (args.output_dir / "selected_features.json").write_text(
        json.dumps(selected_json, indent=2) + "\n")

    fig, axes = plt.subplots(1, 2, figsize=(16, 8), constrained_layout=True)
    corr_all = pd.DataFrame(index=selected, columns=selected, dtype=float)
    for i, left in enumerate(selected):
        for j, right in enumerate(selected):
            groups = ["signal", *plotter.BG_ORDER]
            vals = [abs(correlations[g].loc[left, right]) for g in groups
                    if np.isfinite(correlations[g].loc[left, right])]
            corr_all.loc[left, right] = max(vals) if vals else np.nan
    im = axes[0].imshow(corr_all.astype(float), vmin=0, vmax=1, cmap="magma")
    axes[0].set_xticks(range(len(selected)), selected, rotation=90, fontsize=6)
    axes[0].set_yticks(range(len(selected)), selected, fontsize=6)
    axes[0].set_title("Maximum |weighted correlation| across signal and Z flavours")
    fig.colorbar(im, ax=axes[0], fraction=.046)
    top = audit.sort_values("worst_background_separation", ascending=True).tail(len(audit))
    axes[1].barh(top.feature, top.worst_background_separation, color="#4169a1")
    axes[1].set_xlabel(r"Minimum $|AUC-0.5|$ across Zbb, Zcc, Zss")
    axes[1].set_title("Univariate separation: robust to each background flavour")
    axes[1].grid(axis="x", alpha=.25)
    fig.savefig(args.output_dir / "feature_audit.png", dpi=180)
    plt.close(fig)
    print(json.dumps({"output": str(args.output_dir), "files_per_sample": args.max_files,
                      "candidate_rows": {s: len(arrays[s]["label"]) for s in arrays},
                      "selected_features": selected,
                      "highly_correlated_fallbacks": rejected,
                      "metrics_csv": str(args.output_dir / "feature_metrics.csv"),
                      "dataset": str(dataset_path)},
                     indent=2), flush=True)


if __name__ == "__main__":
    main()
