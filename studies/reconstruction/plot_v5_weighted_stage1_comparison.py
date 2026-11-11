#!/usr/bin/env python3
"""Make BF-weighted Stage-1 Z-flavour plots with a separate signal axis.

This is a descriptive, candidate-level comparison of v5 Stage-1 ROOT chunks.
It does not train or apply a BDT. The Z samples are normalized as
N_Z * BR(Z->qq) / sum(eventsProcessed). The selected candidate counts already
include Stage-1 selection, so Stage-1 efficiency must not be multiplied again.
The signal uses truth only to identify direct candidates for this diagnostic.
"""

import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import sys
import time

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
try:
    import mplhep
except ImportError:
    mplhep = None
import numpy as np
import uproot

if mplhep is not None:
    plt.style.use(mplhep.style.LHCb2)


BASE = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs")
DEFAULT_DIRS = {
    "zbb": BASE / "zbb_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zbb_ecm91",
    "zcc": BASE / "zcc_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zcc_ecm91",
    "zss": BASE / "zss_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zss_ecm91",
    "signal": BASE / "stage1_v5_forced_modes_1m_20261006",
}
COLORS = {"zbb": "#343a40", "zcc": "#8064a2", "zss": "#26966f",
          "signal": "#d94f70"}
LABELS = {"zbb": r"$Z\to b\bar b$", "zcc": r"$Z\to c\bar c$",
          "zss": r"$Z\to s\bar s$", "signal": r"Direct $\Lambda_b\to\Lambda\gamma$"}
BG_ORDER = ("zbb", "zcc", "zss")
OFFLINE_SELECTIONS = json.loads((Path(__file__).resolve().parents[2] /
                                 "config/lb_offline_selections.json").read_text())


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def root_files(sample, directory):
    if sample != "signal":
        return sorted(Path(directory).glob("chunk_*.root"),
                      key=lambda p: int(p.stem.rsplit("_", 1)[-1]))
    modes = sorted(Path(directory).glob(
        "Lb2LambdaGammaPhysics_nev1000000_chunk*/chunk_0.root"))
    return modes


def input_glob(sample, directory):
    if sample != "signal":
        return str(Path(directory) / "chunk_*.root")
    return str(Path(directory) / "Lb2LambdaGammaPhysics_nev1000000_chunk*/chunk_0.root")


def signal_chunk_id(path):
    match = re.search(r"_chunk(\d+)_IDEA_edm4hep", str(path))
    return int(match.group(1)) if match else -1


def discover_specs(branches):
    specs = []

    def add(name, label, group, low, high, bins, branch, transform="direct"):
        specs.append({"name": name, "label": label, "group": group,
                      "edges": np.linspace(low, high, bins + 1).tolist(),
                      "branches": list(branch) if isinstance(branch, tuple) else [branch],
                      "transform": transform})

    kine = "Kinematics and displacement"
    fit_summary = "Masses and helicity angle"
    add("lb_energy", r"$E(\Lambda_b)$ [GeV]", kine, 0, 50, 50, "lb_energy")
    add("lb_p", r"$|p(\Lambda_b)|$ [GeV]", kine, 0, 50, 50, "lb_px", "lb_momentum")
    add("lb_eta", r"$\eta(\Lambda_b)$", kine, -5, 5, 50, "lb_px", "lb_eta")
    add("lb_mass", r"$m(\Lambda_b)$ [GeV]", fit_summary, 4.5, 6.5, 80, "lb_mass")
    add("lambda_p", r"$|p(\Lambda^0)|$ [GeV]", kine, 0, 50, 50, "lb_lambda_px", "lambda_momentum")
    add("lambda_eta", r"$\eta(\Lambda^0)$", kine, -5, 5, 50, "lb_lambda_px", "lambda_eta")
    add("lambda_mass", r"$m(\Lambda^0)$ [GeV]", fit_summary, 1.10, 1.13, 90, "lb_lambda_mass")
    add("lambda_d0", r"$\Lambda^0$ trajectory $d_0$ [mm]", kine, -20, 20, 50, "lambda_d0", "lambda_slot")
    add("lambda_d0_sig", r"Signed $\Lambda^0$-trajectory impact-parameter significance", kine, -50, 50, 50, "lambda_d0_sig", "lambda_slot")
    add("lambda_abs_d0_sig", r"$|d_0(\Lambda^0\text{ trajectory})|/\sigma$", kine, 0, 50, 50, "lambda_d0_sig", "lambda_slot_abs")
    add("lambda_flight_xyz", r"PV$\to$SV flight distance [mm]", kine, 0, 1000, 50, "lambda_flight_xyz", "lambda_slot")
    add("lambda_flight_xyz_sig", r"PV$\to$SV flight significance", kine, 0, 5000, 50, "lambda_flight_xyz_sig", "lambda_slot")
    add("proton_d0sig", r"Proton $d_0$ significance", kine, 0, 500, 50, "lambda_proton_d0sig", "lambda_slot")
    add("pion_d0sig", r"Pion $d_0$ significance", kine, 0, 1500, 50, "lambda_pion_d0sig", "lambda_slot")
    add("gamma_energy", r"$E(\gamma)$ [GeV]", kine, 0, 50, 50, "lb_photon_energy")
    add("gamma_eta", r"$\eta(\gamma)$", kine, -5, 5, 50, "lb_photon_px", "gamma_eta")
    add("cos_theta_p", r"$\cos(\theta_p)$", fit_summary, -1, 1, 50, "lb_cos_theta_p")

    strange = "Armenteros and diphoton-veto observables"
    add("arm_alpha", r"Armenteros $\alpha$", strange, -1, 1, 50, "arm_alpha")
    add("arm_qt", r"Armenteros $q_T$ [GeV]", strange, 0, 1, 50, "arm_qt")
    pair_branch = "gamma_combo_same_hemi_all_mass"
    add("d_pi0", r"Nearest $|m_{\gamma\gamma}-m_{\pi^0}|$ [GeV]",
        strange, 0, .20, 50, pair_branch, "nearest_pi0")
    add("d_eta", r"Nearest $|m_{\gamma\gamma}-m_\eta|$ [GeV]",
        strange, 0, .50, 50, pair_branch, "nearest_eta")
    add("min_pair", r"Minimum same-hemisphere $m_{\gamma\gamma}$ [GeV]",
        strange, 0, 1.5, 50, pair_branch, "min_pair_mass")

    balance = "Opposite hemisphere and Z-balance"
    add("opp_hemi_energy", r"Opposite-hemisphere $\sum E$ [GeV]", balance, 0, 100, 50, "opp_hemi_energy")
    add("opp_hemi_p", r"Opposite-hemisphere $|\sum\vec p|$ [GeV]", balance, 0, 100, 50, "opp_hemi_p")
    add("E_same", r"Same-hemisphere $\sum E$ [GeV]", balance, 0, 100, 50, "E_same")
    add("m_rec", r"Partial recoil mass [GeV]", balance, 0, 100, 50, "m_rec")
    add("m_rec_all", r"Full recoil mass [GeV]", balance, 0, 100, 50, "m_rec_all")
    add("z_partial_deltaE", r"Partial $\Delta E_Z$ [GeV]", balance, -60, 20, 50, "z_partial_deltaE")
    add("z_partial_deltaP", r"Partial $|\Delta\vec p_Z|$ [GeV]", balance, 0, 60, 50, "z_partial_deltaP")
    add("z_full_deltaE", r"Full $\Delta E_Z$ [GeV]", balance, -60, 20, 50, "z_full_deltaE")
    add("z_full_deltaP", r"Full $|\Delta\vec p_Z|$ [GeV]", balance, 0, 60, 50, "z_full_deltaP")
    add("deltaE", r"Candidate-side $\Delta E$ [GeV]", balance, -60, 20, 50, "deltaE")
    add("deltaP", r"Candidate-side $|\Delta\vec p|$ [GeV]", balance, 0, 60, 50, "deltaP")

    thrust = "Decay directions relative to thrust"
    add("lb_thrust_cos", r"$\cos(\Lambda_b,\mathrm{thrust})$", thrust, -1, 1, 50, "lb_thrust_cos")
    add("lb_thrust_abs_cos", r"$|\cos(\Lambda_b,\mathrm{thrust})|$", thrust, 0, 1, 50, "lb_thrust_cos", "abs")
    add("lambda_thrust_cos", r"$\cos(\Lambda^0,\mathrm{thrust})$", thrust, -1, 1, 50, "lb_lambda_thrust_cos")
    add("lambda_thrust_abs_cos", r"$|\cos(\Lambda^0,\mathrm{thrust})|$", thrust, 0, 1, 50, "lb_lambda_thrust_cos", "abs")
    add("gamma_thrust_cos", r"$\cos(\gamma,\mathrm{thrust})$", thrust, -1, 1, 50, "lb_neutral_thrust_cos")
    add("gamma_thrust_abs_cos", r"$|\cos(\gamma,\mathrm{thrust})|$", thrust, 0, 1, 50, "lb_neutral_thrust_cos", "abs")

    # Absolute activity sums and multiplicities around the photon and Lambda axes.
    isolation = "Isolation and nearby activity"
    radii = sorted({
        re.search(r"_R(\d+)_", name).group(1)
        for name in branches
        if re.match(r"^(iso|lambda0_iso)_R\d+_(all|charged|neutral)_energy$", name)
        and re.search(r"_R(\d+)_", name).group(1) in {"02", "20"}
    }, key=int)
    for center, center_label in (("iso", "Photon-centered"),
                                 ("lambda0_iso", r"$\Lambda^0$-centered")):
        for radius in radii:
            for kind in ("all", "charged", "neutral"):
                energy = f"{center}_R{radius}_{kind}_energy"
                count = f"{center}_R{radius}_{kind}_n"
                denominator_available = (
                    "lb_photon_energy" in branches if center == "iso" else
                    all(name in branches for name in
                        ("lb_lambda_px", "lb_lambda_py", "lb_lambda_pz",
                         "lb_lambda_mass")))
                if energy in branches and denominator_available:
                    suffix = "gamma_E" if center == "iso" else "lambda_E"
                    name = f"{center}_R{radius}_{kind}_energy_over_{suffix}"
                    denominator_label = ("E_\\gamma" if center == "iso"
                                         else "E_{\\Lambda^0}")
                    add(name, f"{center_label} $\\Delta R(\\eta,\\phi)={int(radius)/10:.2f}$ {kind}: "
                        f"$\\sum E/{denominator_label}$", isolation, 0, 8, 40,
                        energy, "energy_over_gamma" if center == "iso"
                        else "energy_over_lambda")
                if count in branches:
                    name = f"{center}_R{radius}_{kind}_n"
                    add(name, f"{center_label} $\\Delta R(\\eta,\\phi)={int(radius)/10:.2f}$ {kind}: multiplicity",
                        isolation, 0, 20, 20, count)

    flav = "Flavour-tagging responses"
    for jet in ("associated", "otherjet_max"):
        for tag in ("B", "C", "S", "Q", "G"):
            name = f"lb_flavtag_v5_recojet_is{tag}_flavtag_v5_{jet}"
            if name in branches:
                jet_label = "candidate-associated jet" if jet == "associated" else "other-jet maximum"
                add(name, f"{tag}-score: {jet_label}", flav, 0, 1, 50, name)

    specs = [item for item in specs if all(b in branches for b in item["branches"])]
    return specs


def branch_values(block, spec):
    name = spec["name"]
    transform = spec["transform"]
    if transform == "lb_momentum":
        return np.sqrt(block["lb_px"]**2 + block["lb_py"]**2 + block["lb_pz"]**2)
    if transform == "lb_pt":
        return np.sqrt(block["lb_px"]**2 + block["lb_py"]**2)
    if transform == "lb_eta":
        pt = np.sqrt(block["lb_px"]**2 + block["lb_py"]**2)
        return np.arcsinh(block["lb_pz"] / pt)
    if transform == "lambda_momentum":
        return np.sqrt(block["lb_lambda_px"]**2 + block["lb_lambda_py"]**2 + block["lb_lambda_pz"]**2)
    if transform == "lambda_pt":
        return np.sqrt(block["lb_lambda_px"]**2 + block["lb_lambda_py"]**2)
    if transform == "lambda_eta":
        pt = np.sqrt(block["lb_lambda_px"]**2 + block["lb_lambda_py"]**2)
        return np.arcsinh(block["lb_lambda_pz"] / pt)
    if transform == "gamma_pt":
        return np.sqrt(block["lb_photon_px"]**2 + block["lb_photon_py"]**2)
    if transform == "lambda_slot":
        return block[spec["branches"][0]][block["lb_lambda_slot"]]
    if transform == "lambda_slot_abs":
        return abs(block[spec["branches"][0]][block["lb_lambda_slot"]])
    if transform == "abs":
        return abs(block[spec["branches"][0]])
    if transform == "energy_over_gamma":
        return block[spec["branches"][0]] / block["lb_photon_energy"]
    if transform == "energy_over_lambda":
        p2 = (block["lb_lambda_px"]**2 + block["lb_lambda_py"]**2 +
              block["lb_lambda_pz"]**2)
        energy = np.sqrt(p2 + block["lb_lambda_mass"]**2)
        return block[spec["branches"][0]] / energy
    if transform in {"nearest_pi0", "nearest_eta", "min_pair_mass"}:
        masses = block[spec["branches"][0]]
        valid = ak.where(np.isfinite(masses) & (masses >= 0.), masses, np.inf)
        if transform == "nearest_pi0":
            distances = abs(valid - OFFLINE_SELECTIONS["pi0_mass_gev"])
            return ak.fill_none(ak.min(distances, axis=-1), np.inf)
        if transform == "nearest_eta":
            distances = abs(valid - OFFLINE_SELECTIONS["eta_mass_gev"])
            return ak.fill_none(ak.min(distances, axis=-1), np.inf)
        return ak.fill_none(ak.min(valid, axis=-1), np.inf)
    return block[spec["branches"][0]]


def flat_valid(values, mask):
    selected = values[mask]
    flat = np.asarray(ak.to_numpy(ak.flatten(selected, axis=None)), dtype=float)
    valid = np.isfinite(flat) & (flat > -998.)
    return flat[valid], int(np.count_nonzero(~valid))


def file_hist(path, sample, specs, branches, step_size):
    edges = {s["name"]: np.asarray(s["edges"], dtype=float) for s in specs}
    hists = {s["name"]: np.zeros(len(edges[s["name"]])-1, dtype=np.int64) for s in specs}
    invalid = {s["name"]: 0 for s in specs}
    under = {s["name"]: 0 for s in specs}
    over = {s["name"]: 0 for s in specs}
    candidates = direct = wrong = 0
    open_started = time.monotonic()
    with uproot.open(path) as root:
        tree = root["events"]
        processed = int(root["eventsProcessed"].value) if "eventsProcessed" in root else 0
        selected = int(root["eventsSelected"].value) if "eventsSelected" in root else int(tree.num_entries)
        tree_entries = int(tree.num_entries)
        open_seconds = time.monotonic() - open_started
        read_decode_seconds = 0.
        fill_seconds = 0.
        iterator = iter(tree.iterate(expressions=branches, step_size=step_size, library="ak"))
        while True:
            read_started = time.monotonic()
            try:
                block = next(iterator)
            except StopIteration:
                break
            read_decode_seconds += time.monotonic() - read_started
            fill_started = time.monotonic()
            mass = block["lb_mass"]
            truth = block["lb_truth_matched"] == 1
            n_candidates = int(ak.sum(ak.num(mass, axis=1)))
            candidates += n_candidates
            n_direct = int(ak.sum(ak.sum(truth, axis=1)))
            direct += n_direct
            wrong += n_candidates - n_direct
            mask = truth if sample == "signal" else ~truth
            for spec in specs:
                values = branch_values(block, spec)
                vals, n_invalid = flat_valid(values, mask)
                edges_i = edges[spec["name"]]
                invalid[spec["name"]] += n_invalid
                under[spec["name"]] += int(np.count_nonzero(vals < edges_i[0]))
                over[spec["name"]] += int(np.count_nonzero(vals > edges_i[-1]))
                hists[spec["name"]] += np.histogram(vals, bins=edges_i)[0]
            fill_seconds += time.monotonic() - fill_started
    return {"path": str(path), "bytes": Path(path).stat().st_size,
            "open_seconds": open_seconds,
            "read_decode_seconds": read_decode_seconds,
            "fill_seconds": fill_seconds,
            "events_processed": processed, "events_selected": selected,
            "tree_entries": tree_entries, "candidates": candidates,
            "direct_candidates": direct, "wrong_or_unmatched_candidates": wrong,
            "hists": hists, "invalid": invalid, "underflow": under, "overflow": over}


def process_sample(sample, directory, paths, specs, branches, workers, step_size):
    if not paths:
        raise RuntimeError(f"No Stage-1 ROOT files for {sample} in {directory}")
    totals = {"sample": sample, "directory": str(directory), "files": [],
              "processed_events": 0, "events_selected": 0, "tree_entries": 0,
              "open_seconds": 0., "read_decode_seconds": 0., "fill_seconds": 0.,
              "candidates": 0, "direct_candidates": 0,
              "wrong_or_unmatched_candidates": 0,
              "hists": {s["name"]: np.zeros(len(s["edges"])-1, dtype=np.int64) for s in specs},
              "invalid": {s["name"]: 0 for s in specs},
              "underflow": {s["name"]: 0 for s in specs},
              "overflow": {s["name"]: 0 for s in specs}}
    print(f"{sample}: processing {len(paths)} ROOT files", flush=True)
    started = time.monotonic()
    last_reported = -1
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(file_hist, p, sample, specs, branches, step_size) for p in paths]
        for i, future in enumerate(as_completed(futures), 1):
            row = future.result()
            totals["files"].append({k: row[k] for k in
                ("path", "bytes", "open_seconds", "read_decode_seconds", "fill_seconds",
                 "events_processed", "events_selected", "tree_entries",
                 "candidates", "direct_candidates", "wrong_or_unmatched_candidates")})
            for key in ("open_seconds", "read_decode_seconds", "fill_seconds"):
                totals[key] += row[key]
            for key in ("processed_events", "events_selected", "tree_entries", "candidates",
                        "direct_candidates", "wrong_or_unmatched_candidates"):
                source_key = "events_processed" if key == "processed_events" else key
                totals[key] += row[source_key]
            for spec in specs:
                name = spec["name"]
                for key in ("hists", "invalid", "underflow", "overflow"):
                    totals[key][name] += row[key][name]
            percent = int(100 * i / len(paths))
            # On terminals update every completed file. In redirected logs,
            # update at percentage boundaries to avoid one line per chunk.
            should_report = sys.stderr.isatty() or percent != last_reported or i == len(paths)
            if should_report:
                elapsed = max(time.monotonic() - started, 1e-9)
                rate = i / elapsed
                width = 28
                filled = min(width, int(width * i / len(paths)))
                bar = "=" * filled + ">" * (filled < width) + " " * max(0, width - filled - 1)
                line = (f"\r{sample:>6} [{bar}] {i:>4}/{len(paths):<4} "
                        f"{percent:3d}% | {elapsed:6.1f}s | {rate:5.2f} files/s")
                sys.stderr.write(line)
                sys.stderr.flush()
                last_reported = percent
    sys.stderr.write("\n")
    sys.stderr.flush()
    totals["files"].sort(key=lambda r: r["path"])
    totals["n_files"] = len(paths)
    timed = totals["open_seconds"] + totals["read_decode_seconds"] + totals["fill_seconds"]
    totals["timing_fraction_read_decode"] = (
        totals["read_decode_seconds"] / timed if timed else None)
    totals["timing_fraction_histogram_fill"] = (
        totals["fill_seconds"] / timed if timed else None)
    totals["stage1_event_efficiency"] = (
        totals["events_selected"] / totals["processed_events"]
        if totals["processed_events"] else None)
    totals["candidate_rows_per_processed_event"] = (
        totals["candidates"] / totals["processed_events"]
        if totals["processed_events"] else None)
    return totals


def read_stage1_counters(path):
    """Read the small per-file Stage-1 counters without loading event branches."""
    with uproot.open(path) as root:
        tree = root["events"]
        entries = int(tree.num_entries)
        processed = int(root["eventsProcessed"].value) if "eventsProcessed" in root else 0
        selected = int(root["eventsSelected"].value) if "eventsSelected" in root else entries
    return {"path": str(path), "bytes": Path(path).stat().st_size,
            "events_processed": processed, "events_selected": selected,
            "tree_entries": entries}


def binned_weighted_auc(signal_hist, background_hist):
    """Approximate weighted AUC from common-bin weighted candidate yields."""
    signal_hist = np.asarray(signal_hist, dtype=float)
    background_hist = np.asarray(background_hist, dtype=float)
    if signal_hist.sum() <= 0 or background_hist.sum() <= 0:
        return float("nan")
    below = np.cumsum(background_hist) - background_hist
    auc = float(np.sum(signal_hist * (below + 0.5 * background_hist)) /
                (signal_hist.sum() * background_hist.sum()))
    return max(auc, 1. - auc)


def process_sample_rdataframe(sample, directory, paths, specs, workers, rdf_backend):
    """Fill all candidate histograms in one compiled ROOT event loop."""
    ROOT, cpp_setup, rdf_expression = rdf_backend
    print(f"{sample}: reading Stage-1 counters for {len(paths)} files", flush=True)
    counter_started = time.monotonic()
    with ThreadPoolExecutor(max_workers=min(workers, 4)) as pool:
        futures = [pool.submit(read_stage1_counters, path) for path in paths]
        file_rows = []
        for index, future in enumerate(as_completed(futures), 1):
            file_rows.append(future.result())
            percent = int(100 * index / len(paths))
            if sys.stderr.isatty() or index == len(paths) or percent != int(100 * (index - 1) / len(paths)):
                elapsed = max(time.monotonic() - counter_started, 1e-9)
                sys.stderr.write(f"\r{sample:>6} counters {index:>5}/{len(paths):<5} "
                                 f"{percent:3d}% | {elapsed:6.1f}s")
                sys.stderr.flush()
    sys.stderr.write("\n")
    sys.stderr.flush()
    file_rows.sort(key=lambda row: row["path"])
    counter_seconds = time.monotonic() - counter_started
    chain = ROOT.TChain("events")
    for path in paths:
        # The EOS mount is readable through the local filesystem path. The
        # file:// prefix routes ROOT through TNetXNGFile on this stack and
        # produces invalid-address errors under implicit multithreading.
        chain.Add(str(path))
    df = ROOT.RDataFrame(chain)
    matched = sample == "signal"
    df = (df.Define("v5_n_candidates", "static_cast<ULong64_t>(lb_mass.size())")
            .Define("v5_n_direct", "v5CountTruth(lb_truth_matched, true)"))
    handles = {}
    edge_buffers = []
    for index, spec in enumerate(specs):
        column = f"v5_plot_{index}"
        df = df.Define(column, rdf_expression(spec, matched))
        edges = np.asarray(spec["edges"], dtype="float64")
        rdf_edges = edges.copy()
        rdf_edges[-1] = np.nextafter(rdf_edges[-1], np.inf)
        edge_buffer = array("d", rdf_edges.tolist())
        edge_buffers.append(edge_buffer)
        model = (f"v5_h_{index}", spec["label"], len(edges) - 1,
                 edge_buffer)
        handles[spec["name"]] = df.Histo1D(model, column)
    tree_entries_action = df.Count()
    candidates_action = df.Sum("v5_n_candidates")
    direct_action = df.Sum("v5_n_direct")
    started = time.monotonic()
    # All histograms and counters are booked before this first GetValue, so
    # RDataFrame executes one event loop and shares its branch reads.
    for handle in handles.values():
        handle.GetValue()
    tree_entries = int(tree_entries_action.GetValue())
    candidates = int(candidates_action.GetValue())
    direct = int(direct_action.GetValue())
    rdf_seconds = time.monotonic() - started

    hists = {}
    invalid = {}
    underflow = {}
    overflow = {}
    selected_candidate_count = direct if matched else candidates - direct
    for spec in specs:
        name = spec["name"]
        hist = handles[name].GetValue()
        nbin = hist.GetNbinsX()
        hists[name] = np.asarray([hist.GetBinContent(i + 1)
                                  for i in range(nbin)], dtype=np.int64)
        underflow[name] = int(hist.GetBinContent(0))
        overflow[name] = int(hist.GetBinContent(nbin + 1))
        invalid[name] = max(0, selected_candidate_count - int(hist.GetEntries()))

    processed_events = sum(row["events_processed"] for row in file_rows)
    events_selected = sum(row["events_selected"] for row in file_rows)
    totals = {
        "sample": sample, "directory": str(directory), "files": file_rows,
        "n_files": len(paths), "processed_events": processed_events,
        "events_selected": events_selected, "tree_entries": tree_entries,
        "candidates": candidates, "direct_candidates": direct,
        "wrong_or_unmatched_candidates": candidates - direct,
        "plotted_candidates": direct if matched else candidates - direct,
        "hists": hists, "invalid": invalid, "underflow": underflow,
        "overflow": overflow, "open_seconds": counter_seconds,
        "read_decode_seconds": rdf_seconds, "fill_seconds": 0.,
        "rdataframe_seconds": rdf_seconds,
        "counter_scan_seconds": counter_seconds,
        "stage1_event_efficiency": (events_selected / processed_events
            if processed_events else None),
        "candidate_rows_per_processed_event": (candidates / processed_events
            if processed_events else None),
    }
    print(f"{sample}: RDataFrame event loop {rdf_seconds:.1f}s; "
          f"counter scan {counter_seconds:.1f}s; files={len(paths)}; "
          f"eventsProcessed={processed_events:,}; eventsSelected={events_selected:,}; "
          f"Stage1 efficiency={totals['stage1_event_efficiency']:.6%}", flush=True)
    return totals


def json_safe(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(type(obj).__name__)


def add_text_slide(pdf, title, text, footer):
    fig = plt.figure(figsize=(13.33, 7.5))
    fig.text(.07, .88, title, fontsize=26, weight="bold", va="top")
    fig.text(.08, .76, text, fontsize=15, va="top", linespacing=1.55,
             family="DejaVu Sans")
    fig.text(.07, .04, footer, fontsize=9, color="0.35")
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def plot_deck(output_pdf, summary, specs, samples, config, config_path,
              snapshot, max_files):
    from matplotlib.backends.backend_pdf import PdfPages
    norm = summary["normalization"]
    footer = (f"Stage-1 v5 snapshot {snapshot} | N_Z={norm['N_Z']:.3g} | "
              "background axis: BF-weighted expected candidates; signal on twin axis")
    with PdfPages(output_pdf) as pdf:
        add_text_slide(pdf, "Λb→Λγ v5: flavour-background comparison",
            "Candidate-level distributions after Stage 1\n"
            "Z→bb, Z→cc and Z→ss are normalized by their branching fractions;\n"
            "direct truth-matched Λb→Λγ candidates use the physics HELAMP sample.\n\n"
            f"EOS snapshot: {summary['snapshot_dirs']}\n"
            f"Plot groups: kinematics/displacement, isolation/activity, recoil/balance,\n"
            "thrust alignment, and all ten v5 candidate-aligned FT responses.", footer)
        nlines = []
        for name in (*BG_ORDER, "signal"):
            s = samples[name]
            nlines.append(f"{LABELS[name]}: {s['n_files']} files, "
                          f"{s['processed_events']:,} processed events, "
                          f"{s['candidates']:,} candidates, "
                          f"Stage-1 event efficiency {s['stage1_event_efficiency']:.4%}")
        add_text_slide(pdf, "Snapshot and selection denominator", "\n".join(nlines) +
            "\n\nAll ROOT counters are read from eventsProcessed/eventsSelected. "
            "Z background candidates with truth_matched=1 are excluded from the "
            "combinatorial background stack; signal plots show truth_matched=1 only.\n"
            "Multiple candidates in one event remain multiple rows.", footer)
        br = norm["branching_fractions"]
        norm_text = (
            r"Background candidate weight:  $w_q=N_Z\,\mathcal{B}(Z\to q\bar q)/N_{q,\mathrm{processed}}$" + "\n" +
            r"Signal candidate weight:  $w_s=N_Z\,\mathcal{B}(Z\to b\bar b)\,2f_{b\to\Lambda_b}\,"
            r"\mathcal{B}(\Lambda_b\to\Lambda\gamma)\,\mathcal{B}(\Lambda\to p\pi)/N_{s,\mathrm{generated}}$" + "\n\n" +
            f"N_Z={norm['N_Z']:.3g}; BRbb={br['Zbb']:.4f}; BRcc={br['Zcc']:.4f}; "
            f"BRss={br['Zss']:.4f}; f(b→Λb)={norm['f_Lambdab_per_b']:.3f}.\n"
            "Stage-1 efficiency is reported separately. Because the plotted rows "
            "already passed Stage 1, its effect is in the observed candidate count; "
            "do not multiply that efficiency into the histogram weight a second time.\n\n"
            "The configured Z→ss fraction is an approximation: it assigns one third "
            "of the inclusive down-type rate to ssbar. The right-hand signal scale "
            "is independent, so bar heights across the two axes are not directly comparable.")
        add_text_slide(pdf, "Physical normalization and interpretation", norm_text, footer)

        groups = []
        for group in dict.fromkeys(s["group"] for s in specs):
            members = [s for s in specs if s["group"] == group]
            if group == "Isolation and nearby activity":
                # Compare the selected narrow cone (ΔR=0.20) with a broad
                # ΔR=2.00 cone on the same axes to show the isolation tradeoff.
                isolation_families = {}
                for spec in members:
                    match = re.match(
                        r"^(iso|lambda0_iso)_R(\d+)_(all|charged|neutral)_"
                        r"(energy_over_(?:gamma|lambda)_E|n)$",
                        spec["name"])
                    if match:
                        center, radius, particle_class, quantity = match.groups()
                        family = f"{center} {particle_class} {quantity}"
                        isolation_families.setdefault(family, []).append(
                            (int(radius), spec))
                    else:
                        isolation_families.setdefault(spec["name"], []).append(
                            (0, spec))
                for family, variations in isolation_families.items():
                    page_specs = [spec for _, spec in sorted(variations)]
                    groups.append((f"{group}: {family} (dimensionless $\\Delta R=0.20$ and $2.00$)",
                                   page_specs, 1, 1))
            else:
                for start in range(0, len(members), 6):
                    groups.append((group, members[start:start+6], start // 6 + 1,
                                   (len(members)+5)//6))
        norm_weights = summary["weights"]
        for group, page_specs, part, total_parts in groups:
            if group == "Masses and helicity angle":
                fig, axes = plt.subplots(1, 3, figsize=(13.33, 4.8))
                axes = np.asarray(axes).reshape(-1)
            else:
                fig, axes = plt.subplots(2, 3, figsize=(13.33, 7.5))
                axes = axes.flat
            fig.suptitle(group + (f" — page {part}/{total_parts}" if total_parts > 1 else ""),
                         fontsize=17, y=.98)
            for ax, spec in zip(axes, page_specs):
                edges = np.asarray(spec["edges"], dtype=float)
                centers = (edges[:-1] + edges[1:]) / 2
                width = np.diff(edges)
                bg_values = {name: np.asarray(samples[name]["hists"][spec["name"]],
                                               dtype=float) * norm_weights[name]
                             for name in BG_ORDER}
                signal_values = (np.asarray(samples["signal"]["hists"][spec["name"]],
                                            dtype=float) * norm_weights["signal"])
                bg_max = max((float(np.max(values)) for values in bg_values.values()),
                             default=0.)
                bg_max = max(float(np.max(sum(bg_values.values()))), bg_max)
                signal_max = float(np.max(signal_values)) if len(signal_values) else 0.

                def display_scale(value):
                    if value >= 1.e9:
                        return 1.e9, 9
                    if value >= 1.e6:
                        return 1.e6, 6
                    if value >= 1.e3:
                        return 1.e3, 3
                    return 1., 0

                bg_scale, bg_unit = display_scale(bg_max)
                signal_scale, signal_unit = display_scale(signal_max)
                bottom = np.zeros(len(centers), dtype=float)
                for name in BG_ORDER:
                    y = bg_values[name] / bg_scale
                    ax.bar(centers, y, width=width, bottom=bottom, align="center",
                           color=COLORS[name], linewidth=0, alpha=.87, label=LABELS[name])
                    bottom += y
                ax2 = ax.twinx()
                ys = signal_values / signal_scale
                ax2.stairs(ys, edges, color=COLORS["signal"], linewidth=1.7,
                           label=LABELS["signal"])
                ax.set_title(spec["label"], fontsize=10)
                bg_scale_label = ("candidates/bin" if bg_unit == 0 else
                                  rf"$\times 10^{{{bg_unit}}}$ candidates/bin")
                signal_scale_label = ("candidates/bin" if signal_unit == 0 else
                                      rf"$\times 10^{{{signal_unit}}}$ candidates/bin")
                ax.set_ylabel(f"Expected Z→qq [{bg_scale_label}]", fontsize=8)
                ax2.set_ylabel(f"Expected signal [{signal_scale_label}]",
                               color=COLORS["signal"], fontsize=8)
                if spec["name"] == "lambda_mass":
                    ax.set_yscale("log", nonpositive="clip")
                    ax2.set_yscale("log", nonpositive="clip")
                    positive_bg = np.concatenate([values[values > 0.] / bg_scale
                                                  for values in bg_values.values()])
                    positive_signal = ys[ys > 0.]
                    if positive_bg.size:
                        ax.set_ylim(max(float(positive_bg.min()) * .5, 1.e-12),
                                    float(positive_bg.max()) * 2.)
                    if positive_signal.size:
                        ax2.set_ylim(max(float(positive_signal.min()) * .5, 1.e-12),
                                     float(positive_signal.max()) * 2.)
                ax.tick_params(axis="both", labelsize=7)
                ax2.tick_params(axis="y", labelsize=7, colors=COLORS["signal"])
                ax.grid(axis="y", alpha=.2)
                handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[n])
                           for n in BG_ORDER]
                handles.append(plt.Line2D([0], [0], color=COLORS["signal"],
                                          linewidth=1.7))
                ax.legend(handles, [LABELS[n] for n in (*BG_ORDER, "signal")],
                          loc="upper center", bbox_to_anchor=(.5, .99),
                          ncol=2, frameon=False, fontsize=6,
                          handlelength=1.2, columnspacing=.6, labelspacing=.2)
            for ax in list(axes)[len(page_specs):]:
                ax.set_visible(False)
            fig.tight_layout(rect=(0, .04, 1, .94))
            pdf.savefig(fig)
            plt.close(fig)

        caveats = (
            "This is an in-progress EOS snapshot, not an all-jobs-complete result.\n"
            "Zcc has fewer completed chunks than Zbb and Zss; its statistical precision "
            "is correspondingly lower. The 1M forced signal is used as a conditional "
            "signal-shape/yield estimate under the configured production and branching "
            "assumptions.\n\n"
            "These are Stage-1 variables before offline cuts and before a retrained BDT. "
            "No BDT score is shown. The signal-side axis is independently scaled.\n"
            "The plots do not by themselves establish a final BDT cut, expected dataset, "
            "or polarization sensitivity. After the weighted training sample is frozen, "
            "retrain and validate on source-disjoint chunks, then use PHSP for the final "
            "acceptance curve and build mass–cos(theta_p) fit toys.")
        add_text_slide(pdf, "Current limitations and next steps", caveats, footer)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for sample in DEFAULT_DIRS:
        ap.add_argument(f"--{sample}-dir", type=Path, default=DEFAULT_DIRS[sample])
    ap.add_argument("--config", type=Path, default=Path("config/stage1_v5_weighted_comparison.json"))
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--backend", choices=("uproot", "rdataframe"), default="rdataframe",
                    help="Histogram backend; RDataFrame requires the Key4hep ROOT environment")
    ap.add_argument("--n-z", type=float, help="Override N_Z from the config")
    ap.add_argument("--br-zbb", type=float, help="Override BR(Z->bb)")
    ap.add_argument("--br-zcc", type=float, help="Override BR(Z->cc)")
    ap.add_argument("--br-zss", type=float, help="Override BR(Z->ss); default config is an equal-down-type approximation")
    ap.add_argument("--f-lambdab-per-b", type=float, help="Override f(b->Lambda_b)")
    ap.add_argument("--br-lb-lambda-gamma", type=float,
                     help="Override BR(Lambda_b->Lambda gamma)")
    ap.add_argument("--br-lambda-p-pi", type=float,
                     help="Override BR(Lambda->p pi)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--step-size", default="64 MB")
    ap.add_argument("--max-files", type=int, help="Optional bounded ROOT-file cap per sample")
    ap.add_argument("--snapshot-note", default="v5 Stage-1 chunks present at scan start")
    ap.add_argument("--quiet-files", action="store_true",
                    help="Print each sample's glob and file count, but not every matched path")
    args = ap.parse_args()
    if args.workers < 1:
        ap.error("--workers must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cfg = json.loads(args.config.read_text())
    paths = {name: root_files(name, getattr(args, f"{name}_dir")) for name in DEFAULT_DIRS}
    for name, files in paths.items():
        if args.max_files:
            paths[name] = files[:args.max_files]
            files = paths[name]
        if not files:
            ap.error(f"No Stage-1 ROOT files found for {name}")
        print(f"[{name.upper()}] glob: {input_glob(name, getattr(args, f'{name}_dir'))}", flush=True)
        print(f"[{name.upper()}] matched files: {len(root_files(name, getattr(args, f'{name}_dir')))}; "
              f"files included in this run: {len(files)}", flush=True)
        if not args.quiet_files:
            for path in files:
                print(f"[{name.upper()}] input: {path}", flush=True)
    with uproot.open(paths["zbb"][0]) as root:
        available = set(root["events"].keys())
    specs = discover_specs(available)
    if not specs:
        ap.error("No plottable v5 Stage-1 variables were found")
    branch_set = {"lb_mass", "lb_truth_matched"}
    for spec in specs:
        branch_set.update(spec["branches"])
    # Slot-aligned Lambda fields and derived kinematics need these companion branches.
    for name in ("lb_lambda_slot", "lb_px", "lb_py", "lb_pz", "lb_pt",
                 "lb_lambda_px", "lb_lambda_py", "lb_lambda_pz",
                 "lb_lambda_mass",
                 "lb_photon_px", "lb_photon_py", "lb_photon_pz",
                 "lb_photon_energy", "lb_thrust_cos"):
        if name in available:
            branch_set.add(name)
    branches = sorted(branch_set)
    missing = {}
    for sample, files in paths.items():
        with uproot.open(files[0]) as root:
            absent = sorted(set(branches) - set(root["events"].keys()))
        if absent:
            missing[sample] = absent
    if missing:
        ap.error(f"Stage-1 schemas differ or lack required branches: {missing}")

    br = cfg["branching_fractions"]
    n_z = args.n_z if args.n_z is not None else float(cfg["N_Z"])
    f_lambdab = (args.f_lambdab_per_b if args.f_lambdab_per_b is not None
                 else float(cfg["f_Lambdab_per_b"]))
    for key, value in (("Zbb", args.br_zbb), ("Zcc", args.br_zcc),
                       ("Zss", args.br_zss),
                       ("Lb_to_Lambda_gamma", args.br_lb_lambda_gamma),
                       ("Lambda_to_p_pi", args.br_lambda_p_pi)):
        if value is not None:
            br[key] = value
    if n_z <= 0 or f_lambdab < 0 or any(float(br[k]) < 0 for k in br):
        ap.error("N_Z and branching fractions must be positive; fractions cannot be negative")

    print(f"[SCALE] N_Z={n_z:.8g}; BRbb={br['Zbb']:.8g}; BRcc={br['Zcc']:.8g}; "
          f"BRss={br['Zss']:.8g}; f(b->Lb)={f_lambdab:.8g}; "
          f"BR(Lb->Lgamma)={br['Lb_to_Lambda_gamma']:.8g}; "
          f"BR(Lambda->ppi)={br['Lambda_to_p_pi']:.8g}", flush=True)
    snapshot = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    samples = {}
    rdf_backend = None
    if args.backend == "rdataframe":
        try:
            import ROOT
            from benchmark_v5_rdataframe import cpp_setup, rdf_expression
        except ImportError as error:
            ap.error("RDataFrame backend needs PyROOT from the Key4hep environment; "
                     f"source external/FCCAnalyses/setup.sh first ({error})")
        ROOT.gROOT.SetBatch(True)
        cpp_setup()
        ROOT.EnableImplicitMT(args.workers)
        rdf_backend = (ROOT, cpp_setup, rdf_expression)
    norm_weights = {
        name: n_z * float(br["Z" + name[1:]])
        for name in BG_ORDER
    }
    signal_numerator = (n_z * float(br["Zbb"]) * 2. * f_lambdab *
                        float(br["Lb_to_Lambda_gamma"]) * float(br["Lambda_to_p_pi"]))
    print("[SCALE] Numerators before division by sum(eventsProcessed): " +
          ", ".join(f"{name}={value:.8g}" for name, value in
                     [*( (name, norm_weights[name]) for name in BG_ORDER),
                      ("signal", signal_numerator)]), flush=True)
    for sample in (*BG_ORDER, "signal"):
        directory = getattr(args, f"{sample}_dir")
        if args.backend == "rdataframe":
            samples[sample] = process_sample_rdataframe(
                sample, directory, paths[sample], specs, args.workers, rdf_backend)
        else:
            samples[sample] = process_sample(sample, directory, paths[sample], specs,
                                             branches, args.workers, args.step_size)
        denom = samples[sample]["processed_events"]
        if denom <= 0:
            ap.error(f"{sample} has no positive eventsProcessed denominator")
        if sample == "signal":
            norm_weights[sample] = signal_numerator / denom
            plotted_candidates = samples[sample]["direct_candidates"]
        else:
            norm_weights[sample] /= denom
            plotted_candidates = (samples[sample]["candidates"] -
                                  samples[sample]["direct_candidates"])
        samples[sample]["plotted_candidates"] = plotted_candidates
        samples[sample]["expected_plotted_candidates"] = plotted_candidates * norm_weights[sample]
        print(f"[SCALE:{sample.upper()}] files={samples[sample]['n_files']}; "
              f"sum(eventsProcessed)={denom:,}; sum(eventsSelected)={samples[sample]['events_selected']:,}; "
              f"Stage1 efficiency={samples[sample]['stage1_event_efficiency']:.8%}; "
              f"candidate rows={plotted_candidates:,}; per-candidate weight={norm_weights[sample]:.8g}; "
              f"weighted candidate yield={samples[sample]['expected_plotted_candidates']:.8g}",
              flush=True)
        if args.backend == "rdataframe":
            print(f"[TIMING:{sample.upper()}] counter scan="
                  f"{samples[sample]['counter_scan_seconds']:.1f}s; "
                  f"RDataFrame event loop including histograms="
                  f"{samples[sample]['rdataframe_seconds']:.1f}s", flush=True)
        else:
            print(f"[TIMING:{sample.upper()}] summed per-file open={samples[sample]['open_seconds']:.1f}s; "
                  f"read/decode={samples[sample]['read_decode_seconds']:.1f}s; "
                  f"histogram/transform={samples[sample]['fill_seconds']:.1f}s "
                  "(these are summed worker times, not wall time)", flush=True)
    for name, sample in samples.items():
        sample["expected_selected_candidates"] = sample["plotted_candidates"] * norm_weights[name]
        sample["expected_direct_signal_candidates"] = (
            sample["direct_candidates"] * norm_weights[name] if name == "signal" else None)

    isolation_specs = {spec["name"]: spec for spec in specs
                       if re.search(r"_R(?:02|20)_", spec["name"])}
    radius_auc = []
    for name, spec in isolation_specs.items():
        def extended_hist(sample_name):
            row = samples[sample_name]
            raw = np.asarray(row["hists"][name], dtype=float)
            return np.r_[row["underflow"][name], raw, row["overflow"][name]]
        signal_hist = extended_hist("signal") * norm_weights["signal"]
        background_hist = sum(extended_hist(bg) * norm_weights[bg] for bg in BG_ORDER)
        radius_auc.append({"feature": name,
                           "auc_oriented_signal_vs_weighted_background":
                               binned_weighted_auc(signal_hist, background_hist),
                           "in_range_overflow_included": True,
                           "method": "histogram-binned estimate; AUC orientation chosen for larger separation"})
    if radius_auc:
        pd.DataFrame(radius_auc).to_csv(args.output_dir / "isolation_radius_auc.csv", index=False)
        auc_by_name = {row["feature"]: row["auc_oriented_signal_vs_weighted_background"]
                       for row in radius_auc}
        pairs = []
        for name in isolation_specs:
            if "_R02_" not in name:
                continue
            other = name.replace("_R02_", "_R20_")
            if other in auc_by_name:
                pairs.append((name.replace("_R02_", ""), auc_by_name[name], auc_by_name[other]))
        if pairs:
            fig, ax = plt.subplots(figsize=(11, 6))
            x = np.arange(len(pairs))
            width = .38
            ax.bar(x-width/2, [pair[1] for pair in pairs], width,
                   label=r"$\Delta R=0.20$", color="#4477AA")
            ax.bar(x+width/2, [pair[2] for pair in pairs], width,
                   label=r"$\Delta R=2.00$", color="#EE6677")
            ax.set_xticks(x, [pair[0].replace("_", "\n") for pair in pairs], fontsize=8)
            ax.set_ylim(.5, 1.)
            ax.set_ylabel("Oriented weighted AUC (binned estimate)")
            ax.set_title("Signal separation from the weighted Z background mixture")
            ax.grid(axis="y", alpha=.25)
            ax.legend(frameon=False)
            fig.tight_layout()
            fig.savefig(args.output_dir / "isolation_radius_auc.png", dpi=180)
            plt.close(fig)

    summary = {
        "study": "BF-weighted v5 Stage-1 flavour and signal comparison",
        "histogram_backend": args.backend,
        "snapshot_utc": snapshot, "snapshot_note": args.snapshot_note,
        "snapshot_dirs": {k: str(getattr(args, f"{k}_dir")) for k in DEFAULT_DIRS},
        "normalization": {"N_Z": n_z, "branching_fractions": br,
                          "f_Lambdab_per_b": f_lambdab,
                          "signal_generated_direct_decays_assumed": samples["signal"]["processed_events"],
                          "weights_include_stage1_efficiency_through_observed_candidate_counts": True,
                          "stage1_efficiency_is_not_multiplied_again": True,
                          "zss_branching_fraction_assumption": cfg.get("Z_branching_sources", {}).get("Zss")},
        "weights": norm_weights,
        "isolation_radius_univariate_auc": radius_auc,
        "samples": samples,
        "variables": [{k: v for k, v in s.items() if k != "edges"} | {"edges": s["edges"]}
                      for s in specs],
        "branches_read": branches,
        "root_file_caps_per_sample": args.max_files,
        "config": str(args.config), "config_sha256": digest(args.config),
        "script_sha256": digest(Path(__file__)),
        "stage1_selection": "v5 Stage-1 selected candidate vectors; truth_matched only labels plotted direct signal and removes any direct truth match from the generic-Z background stack",
        "candidate_level": "all candidates retained; multiple candidates per event contribute multiple entries",
        "limitations": [
            "An EOS snapshot with incomplete Zcc and potentially other jobs still running.",
            "The secondary signal axis has an independent scale and cannot be visually compared by bar height with the background axis.",
            "Candidate-level histogram counts do not model correlations among candidates in one event.",
            "This descriptive Stage-1 comparison is not a retrained or validated BDT result.",
            "The signal normalization assumes one forced direct Lambda_b decay per processed signal event.",
        ],
    }
    summary_path = args.output_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, default=json_safe) + "\n")
    pdf_path = args.output_dir / "stage1_v5_weighted_flavour_comparison.pdf"
    plot_deck(pdf_path, summary, specs, samples, cfg, args.config,
              snapshot, args.max_files)
    print(json.dumps({"pdf": str(pdf_path), "summary": str(summary_path),
        "samples": {k: {a: samples[k][a] for a in
            ("n_files", "processed_events", "events_selected", "candidates",
             "direct_candidates", "stage1_event_efficiency", "expected_selected_candidates")}
            for k in samples}, "variables": len(specs), "branches_read": len(branches)},
        indent=2, default=json_safe))


if __name__ == "__main__":
    main()
