#!/usr/bin/env python3
"""Compare same-, opposite-, either- and both-hemisphere b-proxy tags.

Inputs are ``central_loose.py`` output directories.  The non-b cut sequence is
held fixed; only the tag definition changes.  Event counts are unique events,
not candidate rows.  Truth is used only to select the direct signal candidates
for the signal acceptance diagnostic; background samples are not truth-filtered.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

N_Z = 6.0e12
Z_BF = {
    "zbb": 0.15,
    "zcc": 0.1203,
    "zss": 0.156,
    "zud": 0.272,
    "ztautau": 0.03363,
}
NON_B_CUTS = ("pass_same_hemi", "pass_egstar", "pass_mvis",
              "pass_mcorr", "pass_pi0veto", "pass_iso")
TAG_FIELDS = {
    "same": "pass_b_proxy_same_hemi",
    "opposite": "pass_b_proxy_opposite_hemi",
    "either": "pass_b_proxy_either_hemi",
    "both": "pass_b_proxy_both_hemi",
}


def wilson(k: int, n: int, z: float = 1.959963984540054):
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


def load_sample(label: str, path: Path, direct: bool):
    with (path / "candidates.csv").open() as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"{label}: no candidate rows")
    missing = sorted({k for k in NON_B_CUTS + tuple(TAG_FIELDS.values())
                      if k not in rows[0]})
    if missing:
        raise ValueError(f"{label}: rerun central_loose; missing {missing}")

    def f(r, k):
        return float(r[k] or 0.0)

    if direct:
        rows = [r for r in rows if r.get("mc_pair_class") == "same_B_direct_photon"]
    base = [r for r in rows if all(f(r, k) for k in NON_B_CUTS)]
    base_events = {r["event_entry"] for r in base}
    out = {
        "label": label,
        "path": str(path),
        "direct": bool(direct),
        "candidate_rows": len(rows),
        "base_candidates": len(base),
        "base_events": len(base_events),
        "tags": {},
    }
    for name, field in TAG_FIELDS.items():
        hit = [r for r in base if f(r, field)]
        events = {r["event_entry"] for r in hit}
        n_tag = len(events)
        n_base = len(base_events)
        lo, hi = wilson(n_tag, n_base)
        out["tags"][name] = {
            "tag_candidates": len(hit),
            "tag_events": n_tag,
            "tag_fraction_base": n_tag / n_base if n_base else None,
            "tag_fraction_base_wilson95": [lo, hi],
            "tag_fraction_all_events": None,
        }
    return out


def add_event_denominators(results):
    for result in results:
        manifest = Path(result["path"]) / "manifest.json"
        n_events = None
        if manifest.exists():
            n_events = json.loads(manifest.read_text()).get("input", {}).get("events_read")
        if n_events is None:
            events_csv = Path(result["path"]) / "events.csv"
            with events_csv.open() as f:
                n_events = sum(1 for _ in csv.DictReader(f))
        result["processed_events"] = int(n_events)
        result["expected_teraz"] = None
        if result["label"] in Z_BF:
            bf = Z_BF[result["label"]]
            result["expected_teraz"] = {
                "N_Z": N_Z, "BF": bf,
                "scale": N_Z * bf / result["processed_events"],
            }
        for tag in result["tags"].values():
            n_events = result["processed_events"]
            tag["tag_fraction_all_events"] = (
                tag["tag_events"] / n_events if n_events else None)
            tag["tag_fraction_all_events_wilson95"] = (
                list(wilson(tag["tag_events"], n_events)) if n_events else None)
            if result["expected_teraz"]:
                scale = result["expected_teraz"]["scale"]
                tag["expected_teraz"] = tag["tag_events"] * scale
                tag["expected_teraz_upper95"] = (
                    tag["tag_fraction_all_events_wilson95"][1] * n_events * scale
                    if n_events else None)


def markdown(results):
    lines = [
        "# B+ tag-definition comparison",
        "",
        "Unique-event counts after the same non-b cut sequence. "
        "Signal rows are truth-filtered to `same_B_direct_photon` for the "
        "acceptance diagnostic; backgrounds are not truth-filtered.",
        "",
        "| sample | processed | base events | tag | tag events | /base | /all | expected Tera-Z | 95% upper |",
        "|---|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        for name, t in r["tags"].items():
            ef = t["tag_fraction_base"]
            af = t["tag_fraction_all_events"]
            ey = t.get("expected_teraz")
            eu = t.get("expected_teraz_upper95")
            md_ef = f"{ef:.4f}" if ef is not None else "-"
            md_af = f"{af:.4f}" if af is not None else "-"
            md_ey = "%.3e" % ey if ey is not None else "-"
            md_eu = "%.3e" % eu if eu is not None else "-"
            lines.append(
                f"| {r['label']} | {r['processed_events']} | {r['base_events']} | "
                f"{name} | {t['tag_events']} | {md_ef} | {md_af} | "
                f"{md_ey} | {md_eu} |")
    return "\n".join(lines) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", action="append", default=[],
                   metavar="LABEL=OUTDIR", help="central_loose output directory")
    p.add_argument("--direct", action="append", default=[],
                   metavar="LABEL", help="truth-filter this signal sample to direct photons")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--markdown", type=Path)
    args = p.parse_args()

    direct = set(args.direct)
    results = []
    for item in args.sample:
        if "=" not in item:
            p.error(f"--sample must be LABEL=DIR, got {item!r}")
        label, path = item.split("=", 1)
        results.append(load_sample(label, Path(path), label in direct))
    add_event_denominators(results)
    payload = {
        "config": {"N_Z": N_Z, "Z_BF": Z_BF, "non_b_cuts": NON_B_CUTS,
                   "tag_fields": TAG_FIELDS},
        "samples": results,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    if args.markdown:
        args.markdown.parent.mkdir(parents=True, exist_ok=True)
        args.markdown.write_text(markdown(results))
    print(markdown(results))


if __name__ == "__main__":
    main()
