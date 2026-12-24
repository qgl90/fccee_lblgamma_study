#!/usr/bin/env python3
"""Plot the 27 training features as weighted signal vs merged background."""
import argparse
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq

try:
    import mplhep
except ImportError:
    mplhep = None
if mplhep is not None:
    plt.style.use(mplhep.style.LHCb2)
plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9,
})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--features-json", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--step-size", type=int, default=100_000)
    parser.add_argument("--bins", type=int, default=50)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata = json.loads(args.features_json.read_text())
    features = metadata["features"]
    labels = metadata.get("feature_definitions", {})
    columns = [*features, "label", "weight"]
    parquet = pq.ParquetFile(args.dataset)

    # Use a bounded random sample to choose robust display ranges, then stream
    # the complete dataset to fill the physically weighted histograms.
    rng = np.random.default_rng(20261007)
    samples = {name: [] for name in features}
    total_yields = {0: 0., 1: 0.}
    for batch in parquet.iter_batches(batch_size=args.step_size, columns=columns):
        n = batch.num_rows
        take = rng.random(n) < .025
        for name in features:
            values = batch.column(name).to_numpy(zero_copy_only=False)
            chosen = values[take & np.isfinite(values)]
            if len(chosen):
                samples[name].append(chosen)
        y = batch.column("label").to_numpy(zero_copy_only=False)
        w = batch.column("weight").to_numpy(zero_copy_only=False)
        total_yields[0] += float(np.sum(w[y == 0]))
        total_yields[1] += float(np.sum(w[y == 1]))

    edges = {}
    for name in features:
        vals = np.concatenate(samples[name]) if samples[name] else np.array([])
        if not len(vals):
            edges[name] = np.linspace(-1., 1., args.bins + 1)
            continue
        low, high = np.quantile(vals, [.005, .995])
        if not np.isfinite(low + high) or low >= high:
            low, high = float(vals[0]) - .5, float(vals[0]) + .5
        edges[name] = np.linspace(low, high, args.bins + 1)

    hist = {label: {name: np.zeros(args.bins, dtype=float) for name in features}
            for label in (0, 1)}
    for batch in parquet.iter_batches(batch_size=args.step_size, columns=columns):
        y = batch.column("label").to_numpy(zero_copy_only=False)
        w = batch.column("weight").to_numpy(zero_copy_only=False)
        for name in features:
            values = batch.column(name).to_numpy(zero_copy_only=False)
            valid = np.isfinite(values) & np.isfinite(w) & (w > 0)
            for label in (0, 1):
                mask = valid & (y == label)
                hist[label][name] += np.histogram(
                    values[mask], bins=edges[name], weights=w[mask])[0]

    pdf_path = args.output_dir / "signal_vs_merged_background_features.pdf"
    auc_rows = []
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(pdf_path) as pdf:
        for name in features:
            bkg = hist[0][name]
            sig = hist[1][name]
            bkg_norm = bkg / bkg.sum() if bkg.sum() else bkg
            sig_norm = sig / sig.sum() if sig.sum() else sig
            e = edges[name]
            fig, ax = plt.subplots(figsize=(8.5, 5.8))
            ax.stairs(bkg_norm, e, color="#333333", linewidth=1.8,
                      label="Weighted background (Zbb + Zcc + Zss)")
            ax.stairs(sig_norm, e, color="#c43c78", linewidth=1.8,
                      label="Weighted signal")
            ax.set_xlabel(labels.get(name, name))
            ax.set_ylabel("Unit-normalized candidates / bin")
            ax.set_title("Signal vs merged background")
            ax.grid(axis="y", alpha=.25)
            ax.legend(frameon=False, loc="upper right")
            fig.tight_layout()
            pdf.savefig(fig)
            fig.savefig(args.output_dir / f"{name}.png", dpi=160,
                        bbox_inches="tight")
            plt.close(fig)

            # Binned AUC diagnostic, recording the better feature orientation.
            if bkg.sum() and sig.sum():
                fpr = np.r_[0., np.cumsum(bkg[::-1] / bkg.sum())]
                tpr = np.r_[0., np.cumsum(sig[::-1] / sig.sum())]
                auc_high = float(np.trapezoid(tpr, fpr))
                auc_rows.append((name, auc_high, max(auc_high, 1. - auc_high)))

    with (args.output_dir / "feature_binned_auc.csv").open("w") as stream:
        stream.write("feature,auc_high_is_signal,auc_best_orientation\n")
        for row in auc_rows:
            stream.write(f"{row[0]},{row[1]:.8g},{row[2]:.8g}\n")
    (args.output_dir / "comparison_summary.json").write_text(json.dumps({
        "dataset": str(args.dataset), "features": features,
        "weighted_signal_yield": total_yields[1],
        "weighted_background_yield": total_yields[0],
        "histogram_bins": args.bins,
        "range_quantiles": [0.005, 0.995],
        "shapes_unit_normalized": True,
    }, indent=2) + "\n")
    print(json.dumps({"pdf": str(pdf_path), "features": len(features),
                      "weighted_signal_yield": total_yields[1],
                      "weighted_background_yield": total_yields[0],
                      "output_dir": str(args.output_dir)}, indent=2), flush=True)


if __name__ == "__main__":
    main()
