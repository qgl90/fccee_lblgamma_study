#!/usr/bin/env python3
"""Plot v5 Weaver score responses in completed inclusive Zbb Stage-1 chunks."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT


TAGS = ("B", "C", "S", "Q", "G")
BRANCHES = {
    tag: {
        "associated": f"lb_flavtag_v5_recojet_is{tag}_flavtag_v5_associated",
        "otherjet": f"lb_flavtag_v5_recojet_is{tag}_flavtag_v5_otherjet_max",
    }
    for tag in TAGS
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--limit", type=int, help="Optional cap on ROOT files")
    args = parser.parse_args()
    paths = sorted(args.input_dir.glob("chunk_*.root"),
                   key=lambda p: int(p.stem.split("_")[-1]))
    if args.limit:
        paths = paths[:args.limit]
    if not paths:
        parser.error(f"No chunk_*.root files found under {args.input_dir}")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    branches = ["event_entry", "n_lb", "lb_energy", "lb_lambda_mass"]
    branches += [branch for pair in BRANCHES.values()
                 for branch in pair.values()]
    score_values = {tag: {kind: [] for kind in ("associated", "otherjet")}
                    for tag in TAGS}
    representative_values = {tag: {kind: [] for kind in ("associated", "otherjet")}
                             for tag in TAGS}
    files = []
    input_events = tree_entries = all_candidates = region_candidates = 0
    region_events = 0
    invalid_candidates = 0

    for source_id, path in enumerate(paths):
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open ROOT file: {path}")
        tree = root_file.Get("events")
        if not tree:
            raise RuntimeError(f"{path.name} has no events tree")
        available = {branch.GetName() for branch in tree.GetListOfBranches()}
        missing = sorted(set(branches) - available)
        if missing:
            raise RuntimeError(f"{path.name} lacks required branches: {missing}")
        tree.SetBranchStatus("*", 0)
        for branch in branches:
            tree.SetBranchStatus(branch, 1)
        entries = int(tree.GetEntries())
        tree_entries += entries
        counter = root_file.Get("eventsProcessed")
        input_events += int(counter.GetVal()) if counter else entries
        file_candidates = file_region = 0
        for entry in range(entries):
            tree.GetEntry(entry)
            energies = tree.lb_energy
            masses = tree.lb_lambda_mass
            n = int(tree.n_lb)
            file_candidates += n
            all_candidates += n
            candidate_indices = [i for i in range(n)
                                 if float(energies[i]) >= 10.5 and
                                 abs(float(masses[i]) - 1.115683) <= 0.0125]
            if candidate_indices:
                file_region += len(candidate_indices)
                region_candidates += len(candidate_indices)
                region_events += 1
            per_candidate = {tag: {kind: getattr(tree, branch)
                                   for kind, branch in BRANCHES[tag].items()}
                             for tag in TAGS}
            valid_scores = []
            for i in candidate_indices:
                all_valid = True
                for tag in TAGS:
                    for kind in ("associated", "otherjet"):
                        value = float(per_candidate[tag][kind][i])
                        if not np.isfinite(value) or value < 0:
                            invalid_candidates += 1
                            all_valid = False
                        else:
                            score_values[tag][kind].append(value)
                valid_scores.append(all_valid)
            if candidate_indices:
                best = max(candidate_indices, key=lambda i: float(energies[i]))
                for tag in TAGS:
                    for kind in ("associated", "otherjet"):
                        value = float(per_candidate[tag][kind][best])
                        if np.isfinite(value) and value >= 0:
                            representative_values[tag][kind].append(value)
        files.append({"file": path.name, "tree_entries": entries,
                      "candidate_rows": file_candidates,
                      "candidate_rows_common_region": file_region})
        root_file.Close()

    def combine(store, tag, kind):
        values = store[tag][kind]
        return np.asarray(values, dtype=float) if values else np.array([], dtype=float)

    for tag in TAGS:
        for kind in ("associated", "otherjet"):
            score_values[tag][kind] = combine(score_values, tag, kind)
            representative_values[tag][kind] = combine(representative_values, tag, kind)

    summary = {
        "study": "v5 partial inclusive Zbb Stage-1 FT response",
        "input_directory": str(args.input_dir),
        "output_directory": str(args.output_dir),
        "input_files": files,
        "n_files": len(files),
        "input_events_from_eventsProcessed": input_events,
        "events_tree_entries": tree_entries,
        "candidate_rows_before_common_region": all_candidates,
        "candidate_rows_common_region": region_candidates,
        "candidate_bearing_events_common_region": region_events,
        "candidate_rows_missing_invalid_per_score_column_sum": invalid_candidates,
        "common_region": "lb_energy >= 10.5 GeV and abs(lb_lambda_mass - 1.115683 GeV) <= 0.0125 GeV",
        "score_summary_candidate_rows": {},
        "score_summary_one_candidate_per_event": {},
        "event_representative": "highest lb_energy candidate within common region; ties use first candidate slot; no FT score used",
        "limitations": [
            "Partial Zbb chunk snapshot only; outputs may still be arriving.",
            "Unweighted response distributions; no Z branching-fraction or cross-section normalization.",
            "Candidate daughters remain in the two event jets, and the pretrained scores use a reconstructed-PV input variation.",
            "These are classifier outputs, not calibrated probabilities; no rejection claim follows from Zbb alone.",
        ],
    }
    for tag in TAGS:
        for kind in ("associated", "otherjet"):
            for label, arrays, target in (
                ("candidate_rows", score_values, summary["score_summary_candidate_rows"]),
                ("one_candidate_per_event", representative_values,
                 summary["score_summary_one_candidate_per_event"]),
            ):
                v = arrays[tag][kind]
                target.setdefault(tag, {})[kind] = {
                    "n": int(len(v)),
                    "fraction_invalid_or_missing": (float((region_candidates - len(v)) /
                                                           region_candidates)
                                                     if region_candidates else None),
                    "quantiles_05_50_95": ([float(x) for x in np.quantile(v, [.05, .5, .95])]
                                            if len(v) else None),
                }
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    colors = {"B": "#d95f02", "C": "#1b9e77", "S": "#7570b3",
              "Q": "#e6ab02", "G": "#666666"}
    fig, axes = plt.subplots(2, 5, figsize=(17, 7), sharex=True, sharey=True)
    bins = np.linspace(0, 1, 41)
    for col, tag in enumerate(TAGS):
        for row, kind in enumerate(("associated", "otherjet")):
            vals = score_values[tag][kind]
            good = vals[(vals >= 0) & (vals <= 1)]
            ax = axes[row, col]
            if len(good):
                ax.hist(good, bins=bins, density=True, histtype="stepfilled",
                        alpha=.25, color=colors[tag])
                ax.hist(good, bins=bins, density=True, histtype="step",
                        lw=1.8, color=colors[tag])
            ax.text(.04, .92, f"N={len(vals):,}", transform=ax.transAxes,
                    va="top", fontsize=9)
            ax.set_title(f"{tag} score")
            ax.set_xlim(0, 1)
            ax.grid(alpha=.2)
            if col == 0:
                ax.set_ylabel("Candidate density\n" +
                              ("Associated jet" if row == 0 else "Other jet"))
            if row == 1:
                ax.set_xlabel("Weaver score")
    fig.suptitle("v5 FT response in Z→bb | common Stage-2 region | candidate rows")
    fig.tight_layout()
    fig.savefig(args.output_dir / "zbb_candidate_ft_scores.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    for kind, ax in zip(("associated", "otherjet"), axes):
        for tag in TAGS:
            vals = representative_values[tag][kind]
            vals = vals[(vals >= 0) & (vals <= 1)]
            if len(vals):
                ax.hist(vals, bins=bins, density=True, histtype="step", lw=1.8,
                        color=colors[tag], label=f"{tag} (n={len(vals):,})")
        ax.set(xlim=(0, 1), xlabel="Weaver score", title=kind.replace("otherjet", "opposite jet"))
        ax.grid(alpha=.2)
    axes[0].set_ylabel("Density per unit score")
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("v5 FT response in Z→bb | one highest-energy candidate per event")
    fig.tight_layout()
    fig.savefig(args.output_dir / "zbb_event_ft_scores.png", dpi=180)
    plt.close(fig)
    print(json.dumps({key: value for key, value in summary.items()
                      if key != "input_files"}, indent=2))


if __name__ == "__main__":
    main()
