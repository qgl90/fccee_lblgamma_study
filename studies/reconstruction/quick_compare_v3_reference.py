#!/usr/bin/env python3
"""Quick normalized plots from the already materialized v3 reference Parquets."""

# Author: Renato Quagliani (rquaglia@cern.ch)

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lblgamma-mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq

from plot_stage1_v3_reference import ranges, unit_hist, valid
from v3_plot_style import DIAGNOSTIC_LABELS, diagnostic_axis_label


def plot_quick(names, arrays, wrong, output, title):
    for start in range(0, len(names), 12):
        page = names[start:start+12]
        columns = len(page) if len(page) <= 3 else 3 if len(page) <= 9 else 4
        rows = (len(page) + columns - 1) // columns
        fig, axes = plt.subplots(rows, columns, figsize=(4.2*columns, 3.3*rows+0.7),
                                 constrained_layout=True)
        axes = np.atleast_1d(axes).ravel()
        for ax, name in zip(axes, page):
            signal, background = (valid(x) for x in arrays[name])
            low, high = ranges(signal, background, name)
            edges = np.linspace(low, high, 51)
            unit_hist(ax, signal, edges, "Truth-matched Physics", "#2563a6")
            unit_hist(ax, background, edges, "Z→bb candidates", "#d97931")
            unit_hist(ax, valid(wrong[name]), edges, "Physics wrong combinations", "#78818b")
            ax.set(title=DIAGNOSTIC_LABELS.get(name, name.replace("_", " ")),
                   ylabel="Fraction within category / bin",
                   xlabel=diagnostic_axis_label(name) or
                   ("GeV" if name.endswith(("_p", "_E", "energy", "deltaE", "deltaP"))
                    or name in ("lb_mass", "lambda_mass") else "Value"))
            ax.grid(alpha=0.2)
        for ax in axes[len(page):]:
            ax.axis("off")
        axes[0].legend(fontsize=8)
        fig.suptitle(f"{title} • page {start//12+1}")
        fig.savefig(output.parent / f"comparison_{start//12+1}.png", dpi=150)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference-dir", type=Path, required=True,
                    help="reference_mass5_pi0/candidates or reference_mass5")
    ap.add_argument("--variables", nargs="+", required=True,
                    help="Saved scalar candidate columns to compare")
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--selection-label", help="Title for the supplied candidate sample")
    args = ap.parse_args()
    if (args.reference_dir / "signal_-1.parquet").exists():
        files = sorted(args.reference_dir.glob("zbb_*.parquet"))
        signal_file = args.reference_dir / "signal_-1.parquet"
    else:
        files = sorted(args.reference_dir.glob("zbb_*_selected.parquet"))
        signal_file = args.reference_dir / "signal_-1_selected.parquet"
    if not signal_file.exists() or not files:
        ap.error("Reference directory needs signal and Zbb candidate Parquets")
    names = list(dict.fromkeys(args.variables))
    categories = {name: {"signal": [], "wrong": [], "zbb": []} for name in names}
    for path in [signal_file, *files]:
        sample = "signal" if path == signal_file else "zbb"
        try:
            table = pq.read_table(path, columns=["truth_matched", *names])
        except Exception as exc:
            raise ValueError(f"Could not read requested columns from {path}: {exc}") from exc
        labels = table["truth_matched"].to_numpy(zero_copy_only=False)
        for name in names:
            values = table[name].to_numpy(zero_copy_only=False)
            if values.dtype.kind not in "iufb":
                raise ValueError(f"{name} is not a scalar numeric column")
            categories[name]["signal" if sample == "signal" else "zbb"].append(
                values[labels == 1] if sample == "signal" else values[labels != 1])
            if sample == "signal":
                categories[name]["wrong"].append(values[labels != 1])
    arrays = {name: (np.concatenate(item["signal"]), np.concatenate(item["zbb"]))
              for name, item in categories.items()}
    wrong = {name: np.concatenate(item["wrong"]) for name, item in categories.items()}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    title = args.selection_label or ("v3 Stage 1 • Λ ±5 MeV • same-hemisphere π⁰ veto"
                                      if signal_file.name == "signal_-1.parquet" else
                                      "v3 Stage 1 • Λ ±5 MeV • no photon veto")
    plot_quick(names, arrays, wrong, args.output_dir / "comparison.png", title)
    result = {"command": sys.argv, "reference_dir": str(args.reference_dir),
              "selection_label": title,
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "variables": names, "signal_file": str(signal_file),
              "zbb_files": [str(path) for path in files],
              "category_candidates": {key: len(value) for key, value in
                                      (("direct_signal", arrays[names[0]][0]),
                                       ("wrong_signal", wrong[names[0]]),
                                       ("nonmatched_zbb", arrays[names[0]][1]))},
              "normalization": "each candidate category independently normalized to its own count"}
    (args.output_dir / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"plots": str(args.output_dir),
                      "category_candidates": result["category_candidates"]}, indent=2))


if __name__ == "__main__":
    main()
