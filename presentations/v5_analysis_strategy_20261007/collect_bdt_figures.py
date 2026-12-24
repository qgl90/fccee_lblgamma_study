#!/usr/bin/env python3
"""Copy finished v5 BDT training outputs into figures/ and record their SHA-256.

Usage: python3 collect_bdt_figures.py TRAIN_OUTPUT_DIR
TRAIN_OUTPUT_DIR is the --output-dir of studies/reconstruction/train_v5_weighted_bdt.py.
The per-feature pages of feature_distributions_physical_weights.pdf are split
into figures/featdist_<name>.pdf (physically weighted, per flavour) using the
feature order in training_summary.json. The feature slides themselves use the
unit-normalised feat_<name>.png comparison plots (see README).
"""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    src = Path(sys.argv[1]).resolve()
    summary = json.loads((src / "training_summary.json").read_text())
    features = summary["features"]
    FIG.mkdir(exist_ok=True)
    sources = []
    for name in ("weighted_roc_test.png", "test_score_physical_yields.png",
                 "correlation_signal_weighted.png", "correlation_background_mixture_weighted.png",
                 "feature_importance.csv", "training_summary.json"):
        path = src / name
        if path.is_file():
            shutil.copy2(path, FIG / name)
            sources.append((name, path))
    dist = src / "feature_distributions_physical_weights.pdf"
    subprocess.run(["pdfseparate", str(dist), str(FIG / "_page_%d.pdf")], check=True)
    pages = sorted(FIG.glob("_page_*.pdf"), key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    if len(pages) != len(features):
        sys.exit(f"{dist}: {len(pages)} pages but {len(features)} features")
    for feature, page in zip(features, pages):
        page.rename(FIG / f"featdist_{feature}.pdf")
    sources.append(("featdist_*.pdf (one page per feature)", dist))
    with open(HERE / "figures" / "SOURCES.md", "w") as out:
        out.write(f"# Figures copied from {src}\n\n| Figure | Source | SHA-256 of source |\n|---|---|---|\n")
        for name, path in sources:
            out.write(f"| `{name}` | `{path}` | `{sha(path)}` |\n")
    print(f"Copied {len(sources)} sources and {len(features)} feature pages into {FIG}")


if __name__ == "__main__":
    main()
