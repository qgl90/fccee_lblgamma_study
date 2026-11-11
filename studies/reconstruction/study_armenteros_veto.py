#!/usr/bin/env python3
"""Pre-BDT Armenteros study on the frozen offline-selected Physics/Zbb tables.

Truth is used to report categories and never enters the proposed veto box.
The pre-BDT selected Parquet shards are streamed one at a time. The same box
is also evaluated on fixed-BDT survivors as a diagnostic of the known K_S0
contamination; no model is retrained or working point moved.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from armenteros import from_fitted_tuple, passes_veto_box


READ_COLUMNS = ["source_id", "event_entry", "candidate_slot", "lb_sign",
                "truth_matched", "proton_pt", "proton_eta", "pion_pt",
                "pion_eta", "lambda_mass"]
SAVE_COLUMNS = ["source_id", "event_entry", "candidate_slot", "lb_sign",
                "truth_matched", "arm_alpha", "arm_qt_gev", "pass_arm_box"]


def decorate(frame, box):
    frame = frame.copy()
    frame["arm_alpha"], frame["arm_qt_gev"] = from_fitted_tuple(frame)
    frame["pass_arm_box"] = passes_veto_box(
        frame.arm_alpha, frame.arm_qt_gev,
        abs_alpha_min=box["abs_alpha_min"],
        abs_alpha_max=box["abs_alpha_max"],
        qt_min_gev=box["qt_min_gev"], qt_max_gev=box["qt_max_gev"])
    if not frame[["arm_alpha", "arm_qt_gev"]].notna().all().all():
        raise ValueError("Undefined Armenteros value in selected candidate")
    return frame


def count(frame):
    kept = frame.loc[frame.pass_arm_box]
    return {"before_candidates": int(len(frame)),
            "after_candidates": int(len(kept)),
            "before_events": int(frame[["source_id", "event_entry"]].drop_duplicates().shape[0]),
            "after_events": int(kept[["source_id", "event_entry"]].drop_duplicates().shape[0])}


def add_count(total, new):
    for key, value in new.items():
        total[key] = total.get(key, 0) + value


def add_hist(hist, frame, edges):
    hist += np.histogram2d(frame.arm_alpha, frame.arm_qt_gev, bins=edges)[0].astype(np.int64)


def box_patch(ax, box):
    for lo in (-box["abs_alpha_max"], box["abs_alpha_min"]):
        ax.add_patch(Rectangle((lo, box["qt_min_gev"]),
                               box["abs_alpha_max"]-box["abs_alpha_min"],
                               box["qt_max_gev"]-box["qt_min_gev"],
                               fill=False, ec="#ec3838", lw=2.0, ls="--"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepared-dir", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--projection-dir", type=Path, required=True)
    ap.add_argument("--zbb-with-truth", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=Path("config/lb_armenteros_study.json"))
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--max-zbb-chunks", type=int,
                    help="Development check only; results cannot represent full Zbb")
    args = ap.parse_args()
    cfg = json.loads(args.config.read_text())
    box = cfg["veto_box"]
    prepared = json.loads((args.prepared_dir / "summary.json").read_text())
    projection = json.loads((args.projection_dir / "projection.json").read_text())
    if prepared["scenario"] != cfg["input_offline_scenario"]:
        raise ValueError("Prepared dataset and Armenteros study scenario differ")
    fixed_score = projection["validation_choice"]["score"]
    edges = (np.linspace(*cfg["plot_range"]["alpha"], 121),
             np.linspace(*cfg["plot_range"]["qt_gev"], 89))
    hist = {name: np.zeros((len(edges[0])-1, len(edges[1])-1), dtype=np.int64)
            for name in ("signal_true", "signal_wrong", "zbb_background",
                         "zbb_direct", "post_bdt_ks_fake", "post_bdt_other_zbb")}
    counts = {name: {} for name in hist}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    signal = decorate(pd.read_parquet(args.prepared_dir / "signal_-1_selected.parquet",
                                      columns=READ_COLUMNS), box)
    signal[SAVE_COLUMNS].to_parquet(args.output_dir / "physics_pre_bdt_armenteros.parquet",
                                    index=False)
    for label, mask in (("signal_true", signal.truth_matched.eq(1)),
                        ("signal_wrong", signal.truth_matched.ne(1))):
        part = signal.loc[mask]
        add_count(counts[label], count(part))
        add_hist(hist[label], part, edges)

    writer = None
    records = prepared["records"][1:]
    if args.max_zbb_chunks is not None:
        records = records[:args.max_zbb_chunks]
    try:
        for index, record in enumerate(records, 1):
            path = args.prepared_dir / f"zbb_{record['source_id']}_selected.parquet"
            part = decorate(pd.read_parquet(path, columns=READ_COLUMNS), box)
            if len(part):
                table = pa.Table.from_pandas(part[SAVE_COLUMNS], preserve_index=False)
                if writer is None:
                    writer = pq.ParquetWriter(args.output_dir / "zbb_pre_bdt_armenteros.parquet",
                                              table.schema, compression="zstd")
                writer.write_table(table)
            for label, mask in (("zbb_background", part.truth_matched.ne(1)),
                                ("zbb_direct", part.truth_matched.eq(1))):
                subset = part.loc[mask]
                add_count(counts[label], count(subset))
                add_hist(hist[label], subset, edges)
            if index % 100 == 0 or index == len(records):
                print(f"Processed {index}/{len(records)} Zbb selected shards", flush=True)
    finally:
        if writer is not None:
            writer.close()

    scored = pd.read_parquet(args.model_dir / "scored_selected" / "signal_-1_selected.parquet",
                             columns=READ_COLUMNS+["bdt_score"])
    scored = decorate(scored.loc[(scored.truth_matched == 1) &
                                  (scored.bdt_score >= fixed_score)], box)
    post_bdt_signal = count(scored)
    zbb_final = pd.read_parquet(args.zbb_with_truth)
    zbb_final = decorate(zbb_final.loc[zbb_final.truth_matched != 1], box)
    for label, mask in (("post_bdt_ks_fake", zbb_final.lambda_category_detailed.eq(
                            "K_S0 -> pi pi assigned as p pi")),
                        ("post_bdt_other_zbb", zbb_final.lambda_category_detailed.ne(
                            "K_S0 -> pi pi assigned as p pi"))):
        part = zbb_final.loc[mask]
        add_count(counts[label], count(part))
        add_hist(hist[label], part, edges)
    zbb_final[SAVE_COLUMNS+["lambda_category_detailed"]].to_parquet(
        args.output_dir / "zbb_post_bdt_armenteros_truth_audit.parquet", index=False)

    result = {"input_scenario": prepared["scenario"],
              "input_prepared_summary": str(args.prepared_dir / "summary.json"),
              "input_zbb_chunks": len(records),
              "full_catalog_chunks": len(prepared["records"])-1,
              "input_processed_events": prepared["events_processed"],
              "fixed_bdt_score_for_residual_audit": fixed_score,
              "alpha_definition": "(pL_positive-pL_negative)/(pL_positive+pL_negative)",
              "qt_definition": "daughter momentum transverse to fitted pair momentum [GeV]",
              "veto_box": box, "counts": counts,
              "post_bdt_direct_signal": post_bdt_signal,
              "post_bdt_nonmatched_zbb": {
                  "before_candidates": counts["post_bdt_ks_fake"]["before_candidates"]+
                                       counts["post_bdt_other_zbb"]["before_candidates"],
                  "after_candidates": counts["post_bdt_ks_fake"]["after_candidates"]+
                                      counts["post_bdt_other_zbb"]["after_candidates"]},
              "exploratory_cut_not_reference": True}
    (args.output_dir / "armenteros_study.json").write_text(json.dumps(result, indent=2)+"\n")

    panels = (("signal_true", "True Physics Λb→Λγ"),
              ("zbb_background", "Inclusive Zbb nonmatched, before BDT"),
              ("post_bdt_ks_fake", "Truth K_S0 fakes after BDT"),
              ("post_bdt_other_zbb", "Other Zbb nonmatched after BDT"))
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), squeeze=False)
    for ax, (key, title) in zip(axes.flat, panels):
        values = hist[key]
        positive = values[values > 0]
        vmax = positive.max() if positive.size else 1
        im = ax.pcolormesh(edges[0], edges[1], values.T,
                           norm=LogNorm(vmin=1, vmax=max(2, vmax)), cmap="viridis")
        box_patch(ax, box)
        ax.set(xlabel=r"Charge-signed Armenteros $\alpha$",
               ylabel=r"$q_T$ [GeV]", title=f"{title} ({counts[key]['before_candidates']:,})")
        fig.colorbar(im, ax=ax, label="Candidates / bin")
    fig.suptitle("Fitted-track Armenteros plane | Λ mass ±5 MeV and raw π⁰ veto\n"
                 "Red dashed rectangles show an exploratory K_S0-like veto region", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, .93))
    fig.savefig(args.output_dir / "armenteros_plane.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for ax, axis, bin_edges, span in ((axes[0], 0, edges[0],
                                     (box["abs_alpha_min"], box["abs_alpha_max"])),
                                    (axes[1], 1, edges[1],
                                     (box["qt_min_gev"], box["qt_max_gev"]))):
        for key, label, color in (("signal_true", "True Physics signal", "#2670a8"),
                                  ("zbb_background", "Zbb nonmatched before BDT", "#b13d46"),
                                  ("post_bdt_ks_fake", "K_S0 fakes after BDT", "#d89132")):
            values = hist[key].sum(axis=1-axis).astype(float)
            if values.sum():
                ax.stairs(values/values.sum(), bin_edges, lw=2, color=color, label=label)
        if axis == 0:
            ax.axvspan(span[0], span[1], color="gray", alpha=.18)
            ax.axvspan(-span[1], -span[0], color="gray", alpha=.18)
            ax.set_xlabel(r"Charge-signed Armenteros $\alpha$")
        else:
            ax.axvspan(*span, color="gray", alpha=.18)
            ax.set_xlabel(r"$q_T$ [GeV]")
        ax.set_ylabel("Fraction of candidates / bin")
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Armenteros projections | shaded ranges form a 2D veto only when both conditions hold")
    fig.tight_layout()
    fig.savefig(args.output_dir / "armenteros_projections.png", dpi=180)
    plt.close(fig)
    print(json.dumps(result["counts"], indent=2))


if __name__ == "__main__":
    main()
