#!/usr/bin/env python3
"""Study pi0/eta and diphoton-mass vetoes after the 5 MeV Lambda cut.

Compare selected same-hemisphere, raw same-hemisphere, and all-raw-photon
pair definitions on the same physics-signal and forced-eta candidates.
Optional Zbb audit tables supply the partner definition used in preparation.
"""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq


FLAT_COLUMNS = [
    "source_id", "event_entry", "candidate_slot", "lambda_mass", "lb_mass",
    "truth_matched", "proton_mc_parent_index", "pion_mc_parent_index",
    "proton_mc_parent_pdg", "mass_hypothesis_correct",
    "photon_mc_parent_pdg", "proton_mc_grandparent_index",
    "photon_mc_grandparent_index", "proton_mc_grandparent_pdg",
]
PAIR_OPTIONS = (
    ("selected_same_hemisphere", "gamma_combo_same_hemi_selected_mass"),
    ("raw_same_hemisphere", "gamma_combo_same_hemi_all_mass"),
    ("all_raw_type22", "gamma_combo_other_gamma_mass"),
)
PAIR_FROM_PREPARED = {"same_hemi_selected": "selected_same_hemisphere",
                      "same_hemi_all": "raw_same_hemisphere",
                      "all_raw_type22": "all_raw_type22"}
NATIVE_COLUMNS = ["source_id", "event_entry", "candidate_slot", "lambda_mass",
                  "lb_mass", "truth_matched", "d_pi0", "d_eta", "min_pair"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def feeddown(frame):
    return ((frame.proton_mc_parent_index >= 0) &
            (frame.proton_mc_parent_index == frame.pion_mc_parent_index) &
            (abs(frame.proton_mc_parent_pdg) == 3122) &
            (frame.mass_hypothesis_correct == 1) &
            (abs(frame.photon_mc_parent_pdg) == 221) &
            (frame.proton_mc_grandparent_index >= 0) &
            (frame.proton_mc_grandparent_index == frame.photon_mc_grandparent_index) &
            (abs(frame.proton_mc_grandparent_pdg) == 5122)).to_numpy()


def pair_metrics(lists, cfg):
    pi0 = np.full(len(lists), np.inf)
    eta = np.full(len(lists), np.inf)
    minimum = np.full(len(lists), np.inf)
    has_partner = np.zeros(len(lists), bool)
    for i, values in enumerate(lists):
        pairs = np.asarray([m for m in (values or []) if m is not None and np.isfinite(m)])
        if len(pairs):
            has_partner[i] = True
            pi0[i] = np.min(abs(pairs-cfg["pi0_mass_gev"]))
            eta[i] = np.min(abs(pairs-cfg["eta_mass_gev"]))
            minimum[i] = np.min(pairs)
    return pi0, eta, minimum, has_partner


def add_counts(result, category, definition, labels, frame, base, metrics, cfg):
    d_pi0, d_eta, min_pair, has = metrics
    pi0 = d_pi0 > cfg["pi0_half_window_mev"]/1000.
    eta = d_eta > cfg["eta_half_window_mev"]/1000.
    cuts = {"baseline": np.ones(len(frame), bool), "pi0": pi0,
            "pi0_eta": pi0 & eta,
            "min_gg_gt_1": min_pair > 1.0,
            "min_gg_gt_1p5": min_pair > 1.5}
    event = frame.event_entry.to_numpy()
    source = frame.source_id.to_numpy()
    own = labels == category
    for cut, passed in cuts.items():
        keep = base & own & passed
        keys = set(zip(source[keep].tolist(), event[keep].tolist()))
        result[category][definition][cut]["candidates"] += int(keep.sum())
        result[category][definition][cut]["events"] += len(keys)
    result[category][definition]["partner_state"]["has_partner"] += int((base & own & has).sum())
    result[category][definition]["partner_state"]["no_partner"] += int((base & own & ~has).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--signal", type=Path, required=True,
                    help="100k physics candidate Parquet with both pair lists")
    ap.add_argument("--eta", type=Path, required=True,
                    help="100k forced eta candidate Parquet with both pair lists")
    ap.add_argument("--zbb-audit-dir", type=Path,
                    help="Optional native Zbb audit shards; raw-pair definition only")
    ap.add_argument("--config", type=Path, default=Path("config/lb_offline_selections.json"))
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    cfg = json.loads(args.config.read_text())
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result = defaultdict(lambda: defaultdict(lambda: defaultdict(Counter)))
    available_definitions = None
    for sample, path in (("signal", args.signal), ("eta", args.eta)):
        schema = pq.read_schema(path)
        pairs = [(label, branch) for label, branch in PAIR_OPTIONS
                 if branch in schema.names]
        if "gamma_combo_same_hemi_selected_mass" not in schema.names and \
                "same_hemisphere_diphoton_masses_gev" in schema.names:
            pairs.insert(0, ("selected_same_hemisphere",
                             "same_hemisphere_diphoton_masses_gev"))
        if available_definitions is None:
            available_definitions = [label for label, _ in pairs]
        elif [label for label, _ in pairs] != available_definitions:
            raise ValueError("Signal and eta files have different photon pair definitions")
        if not pairs:
            raise ValueError(f"No photon-pair mass branches in {path}")
        table = pq.read_table(path, columns=FLAT_COLUMNS+[branch for _, branch in pairs])
        frame = table.drop([branch for _, branch in pairs]).to_pandas()
        labels = np.where(frame.truth_matched.to_numpy() == 1,
                          "direct_signal", "wrong_signal") if sample == "signal" else \
                 np.where(feeddown(frame), "matched_feeddown", "wrong_eta")
        lo, hi = cfg["lb_mass_range_gev"]
        base = ((frame.lb_mass >= lo) & (frame.lb_mass <= hi) &
                (abs(frame.lambda_mass-cfg["lambda_reference_gev"]) <= .005)).to_numpy()
        for definition, branch in pairs:
            metrics = pair_metrics(table[branch].to_pylist(), cfg)
            for category in np.unique(labels):
                add_counts(result, category, definition, labels, frame, base, metrics, cfg)
    if args.zbb_audit_dir:
        audit_manifest = json.loads((args.zbb_audit_dir / "summary.json").read_text())
        zbb_definition = PAIR_FROM_PREPARED[audit_manifest.get(
            "pair_definition", "all_raw_type22")]
        for path in sorted(args.zbb_audit_dir.glob("zbb_*_audit.parquet")):
            frame = pq.read_table(path, columns=NATIVE_COLUMNS).to_pandas()
            labels = np.where(frame.truth_matched == 1, "direct_in_zbb", "zbb_other")
            lo, hi = cfg["lb_mass_range_gev"]
            base = ((frame.lb_mass >= lo) & (frame.lb_mass <= hi) &
                    (abs(frame.lambda_mass-cfg["lambda_reference_gev"]) <= .005)).to_numpy()
            metrics = (frame.d_pi0.to_numpy(), frame.d_eta.to_numpy(),
                       frame.min_pair.to_numpy(), np.isfinite(frame.min_pair.to_numpy()))
            for category in np.unique(labels):
                add_counts(result, category, zbb_definition, labels.to_numpy()
                           if hasattr(labels, "to_numpy") else labels,
                           frame, base, metrics, cfg)
    serial = {cat: {definition: {cut: dict(counts) for cut, counts in cuts.items()}
                    for definition, cuts in defs.items()} for cat, defs in result.items()}
    report = {"input": {"signal": str(args.signal), "eta": str(args.eta),
                        "zbb_audit_dir": str(args.zbb_audit_dir) if args.zbb_audit_dir else None},
              "input_sha256": {"signal": sha(args.signal), "eta": sha(args.eta)},
              "config": str(args.config), "config_sha256": sha(args.config),
              "selection": "4.7<=m(Lambda gamma)<=6.5 GeV and |m(p pi)-m(Lambda PDG)|<=5 MeV",
              "definitions": {"selected_same_hemisphere":
                  "other selected Photon#0 photons on Lambda hemisphere; empty list passes",
                  "raw_same_hemisphere":
                  "other raw type-22 photons on Lambda hemisphere; empty list passes",
                  "all_raw_type22": "all other raw type-22 photons; empty list passes"},
              "counts": serial,
              "limitation": "Zbb audit reports only its prepared partner definition. Forced eta counts are not physical Zbb yields."}
    (args.output_dir / "feeddown_veto_counts.json").write_text(json.dumps(report, indent=2) + "\n")
    fig, axes = plt.subplots(1, len(available_definitions),
                             figsize=(6*len(available_definitions), 4.7), squeeze=False)
    for ax, definition in zip(axes.flat, available_definitions):
        categories = [name for name in ("direct_signal", "matched_feeddown", "zbb_other")
                      if definition in serial.get(name, {})]
        cuts = ["baseline", "pi0", "pi0_eta", "min_gg_gt_1", "min_gg_gt_1p5"]
        display = ["Before veto", "π⁰", "π⁰ + η", "min mγγ > 1", "min mγγ > 1.5"]
        for category in categories:
            baseline = serial[category][definition]["baseline"]["candidates"]
            y = [serial[category][definition][cut]["candidates"]/baseline
                 if baseline else np.nan for cut in cuts]
            ax.plot(display, y, ".-", label=category.replace("_", " "))
        ax.set(ylabel="Retention after Lambda ±5 MeV", ylim=(0, 1.05),
               title=definition)
        ax.tick_params(axis="x", rotation=30)
        ax.legend()
    fig.tight_layout()
    fig.savefig(args.output_dir / "veto_retention.png", dpi=160)
    plt.close(fig)
    print(json.dumps({name: serial[name] for name in ("direct_signal", "matched_feeddown", "zbb_other")
                      if name in serial}, indent=2))


if __name__ == "__main__":
    main()
