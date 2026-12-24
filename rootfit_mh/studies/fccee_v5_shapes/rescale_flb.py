#!/usr/bin/env python3
"""Toy-fit inputs for another b -> Lambda_b fraction, from frozen inputs of derive_fit_inputs.py.

f(Lambda_b) multiplies the Lambda gamma signal and the Lambda eta / Lambda pi0 feed-down. Shapes, acceptance and the
Z->qq background are unchanged, so only yields are rescaled. Both fractions are read from study files. The reference
directory is not modified; the feed-down template file (root_file) stays the reference one.

  myenv/run python rootfit_mh/studies/fccee_v5_shapes/rescale_flb.py --reference REF_DIR --output-dir NEW_DIR
"""
import argparse
import json
from pathlib import Path
import sys

import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))


def f_lb(study):
    return float(yaml.safe_load(Path(study).read_text())["normalisation"]["constants"]["f_Lb"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", type=Path, required=True, help="directory with fit_inputs.json and feeddown/")
    ap.add_argument("--reference-study", type=Path, default=REPO / "config/studies/lbgamma_v5_production.yaml")
    ap.add_argument("--study", type=Path, default=REPO / "config/studies/lbgamma_v5_flb0084.yaml")
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    out, ref = args.output_dir.resolve(), args.reference.resolve()
    if out == ref:
        raise SystemExit("the output directory must differ from the reference")
    old, new = f_lb(args.reference_study), f_lb(args.study)
    k = new / old
    fit = json.loads((ref / "fit_inputs.json").read_text())
    feed = json.loads((ref / "feeddown/feeddown_lambda_eta.json").read_text())

    y = fit["yields_fit_range"]
    y["signal"] *= k
    y["feed_down_not_in_model"] = {n: v * k for n, v in y["feed_down_not_in_model"].items()}
    y["nData"] = y["signal"] + y["background_total_conservative"]
    y["fSig"] = y["signal"] / y["nData"]
    for key in ("expected_yield", "expected_yield_signal_window_5400_5900", "weight_per_candidate"):
        feed[key] *= k
    note = {"f_Lb_reference": old, "f_Lb": new, "scale": k, "reference": str(ref), "study": str(args.study)}
    fit["rescale_flb"] = feed["rescale_flb"] = note

    (out / "feeddown").mkdir(parents=True, exist_ok=True)
    (out / "fit_inputs.json").write_text(json.dumps(fit, indent=1) + "\n")
    (out / "feeddown/feeddown_lambda_eta.json").write_text(json.dumps(feed, indent=1) + "\n")
    from derive_fit_inputs import write_inputs
    write_inputs(fit, out, fit["alpha_gen_for_toys"], fit["signal_model_for_toys"])
    print(f"f_Lb {old} -> {new} (x{k:.4f}): S {y['signal']:.0f}, B {y['background_total_conservative']:.0f}, "
          f"nData {y['nData']:.0f}, fSig {y['fSig']:.5f}, Lambda eta {feed['expected_yield']:.0f}")


if __name__ == "__main__":
    main()
