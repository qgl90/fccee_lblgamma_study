#!/usr/bin/env python3
"""Summarize proton, pion and photon truth on saved post-BDT Zbb rows."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def lambda_category(frame):
    proton = frame.proton_mc_pdg.abs()
    pion = frame.pion_mc_pdg.abs()
    common_ks = (proton == 211) & (pion == 211) & \
        (frame.proton_mc_parent_pdg.abs() == 310) & \
        (frame.pion_mc_parent_pdg.abs() == 310) & \
        (frame.proton_mc_parent_index >= 0) & \
        (frame.proton_mc_parent_index == frame.pion_mc_parent_index)
    category = pd.Series("Other/wrong or unmatched pair", index=frame.index)
    category.loc[(proton == 2212) & (pion == 211)] = "Correct p/pi IDs, wrong ancestry"
    category.loc[common_ks] = "K_S0 -> pi pi assigned as p pi"
    category.loc[frame.lambda_truth_matched == 1] = "True Lambda -> p pi"
    return category


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rows", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    frame = pd.read_parquet(args.rows)
    frame["lambda_category_detailed"] = lambda_category(frame)
    nonmatched = frame.loc[frame.truth_matched != 1]
    direct = frame.loc[frame.truth_matched == 1]
    result = {"all_post_bdt_zbb_candidates": len(frame),
              "direct_truth_matched_Lambda_b_to_Lambda_gamma": len(direct),
              "nonmatched_background_candidates": len(nonmatched),
              "nonmatched_after_eta": int(nonmatched.pass_eta.sum()),
              "lambda_category_nonmatched": nonmatched.lambda_category_detailed.value_counts().to_dict(),
              "photon_origin_nonmatched": nonmatched.photon_origin.value_counts().to_dict(),
              "photon_parent_abs_pdg_nonmatched": nonmatched.photon_mc_parent_pdg.abs().value_counts().to_dict(),
              "lambda_category_after_eta": nonmatched.loc[nonmatched.pass_eta,
                  "lambda_category_detailed"].value_counts().to_dict(),
              "photon_origin_after_eta": nonmatched.loc[nonmatched.pass_eta,
                  "photon_origin"].value_counts().to_dict(),
              "truth_table": str(args.output_dir / "post_bdt_zbb_truth_detailed.parquet")}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(args.output_dir / "post_bdt_zbb_truth_detailed.parquet", index=False)
    frame.to_csv(args.output_dir / "post_bdt_zbb_truth_detailed.csv", index=False)
    (args.output_dir / "zbb_ancestry_detailed.json").write_text(json.dumps(result, indent=2) + "\n")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.3))
    for ax, column, title in ((axes[0], "lambda_category_detailed", "Proton-pion ancestry"),
                              (axes[1], "photon_origin", "Candidate-photon ancestry")):
        all_counts = nonmatched[column].value_counts().sort_values()
        after = nonmatched.loc[nonmatched.pass_eta, column].value_counts().reindex(
            all_counts.index, fill_value=0)
        ax.barh(all_counts.index, all_counts.values, color="#bd4b52", alpha=.45,
                label="After pi0 + BDT")
        ax.barh(all_counts.index, after.values, color="#9e3039",
                label="Also pass eta veto")
        ax.set(xlabel="Nonmatched Zbb candidates", title=title)
        ax.grid(axis="x", alpha=.2)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle(f"Zbb MC truth after fixed BDT | {len(nonmatched)} nonmatched background; "
                 f"{len(direct)} genuine direct signal candidates kept separate", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, .93))
    fig.savefig(args.output_dir / "zbb_ancestry_detailed.png", dpi=180)
    plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
