#!/usr/bin/env python3
"""Disentangle the Pythia 8.306 exclusive and inclusive K*γ topologies.

The explicit channel appends K* first and γ second. Mode 31 moves the known
photon ahead of the hadrons picked from its quark pair and does not veto an
exclusive overlap. The pinned Delphes/EDM4hep chain preserves the ordering.
This convention is specific to these production inputs, not a truth tag.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import uproot

from kstar_bd_rate_audit import ARCHIVE, REPO, STATUS, TRAINING, archived_input_map, winners
from kstar_generated_census import BRANCHES


def ordered_origin(pdg, b, e, d, parent, signed_kstar):
    ids = d[b[parent]:e[parent]]
    if len(ids) != 2 or ids[1] != ids[0] + 1:
        return "unresolved_order"
    children = tuple(int(pdg[j]) for j in ids)
    if children == (signed_kstar, 22):
        return "Kstar_first"
    if children == (22, signed_kstar):
        return "photon_first"
    return "unresolved_order"


def _count_file(args):
    raw, stage, chains, selected, selected_only = args
    target = defaultdict(list)
    for entry, parent, pdg, kstar, direct, visible in chains:
        if direct and (not selected_only or (visible and entry in selected)):
            target[entry].append((parent, pdg, kstar, visible))
    parents = {}
    if selected:
        with uproot.open(stage) as f:
            idx, p = f["events"].arrays(["event_entry", "bk_mc_index"], how=tuple)
        by_label = {row["event_entry"]: (entry, row["slot"]) for entry, row in selected.items()}
        for label, bs in zip(idx, p, strict=True):
            key = by_label.get(int(label))
            if key is not None:
                entry, slot = key
                if entry in parents:
                    raise ValueError(f"duplicate Stage-1 label: {stage} {label}")
                parents[entry] = int(bs[slot])
        if set(parents) != set(selected):
            raise ValueError(f"missing Stage-1 label: {stage}")
    out = Counter()
    matches = {}
    if target:
        with uproot.open(f"root://eospublic.cern.ch/{raw}", timeout=25) as f:
            tree = f["events"]
            for entry, rows in sorted(target.items()):
                a = tree.arrays(BRANCHES, entry_start=entry, entry_stop=entry + 1, library="np", how=dict)
                pdg, b, e, d = (a[n][0] for n in BRANCHES)
                for parent, pid, kstar, visible in rows:
                    if int(pdg[parent]) != pid:
                        raise ValueError(f"generator parent changed: {raw} {entry}")
                    origin = ordered_origin(pdg, b, e, d, parent, kstar)
                    out[(pid, origin, "all")] += 1
                    if visible:
                        out[(pid, origin, "charged_Kpi")] += 1
                        if parents.get(entry) == parent:
                            matches[entry] = (parent, origin)
    return out, matches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--status", type=Path, default=REPO / STATUS)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--selected-only", action="store_true", help="export routes for archived Bd truth winners only")
    args = parser.parse_args()
    a, t = (json.loads((REPO / p).read_text()) for p in (ARCHIVE, TRAINING))
    mapping = archived_input_map(a, t, args.status)
    full = json.loads(args.census.read_text())
    by_input = defaultdict(dict)
    for (raw, entry), r in winners(a["records"], mapping).items():
        if r["class"] == "signal":
            by_input[raw][entry] = r
    tasks = []
    for stage, raw in mapping.items():
        if args.selected_only and not by_input[raw]:
            continue
        saved = json.loads((args.checkpoint / (Path(raw).stem + ".json")).read_text())
        if saved["input"] != raw or saved["signature"] != full["script_sha256"]:
            raise ValueError(f"checkpoint is not from the supplied census: {raw}")
        tasks.append((raw, stage, saved["chains"], by_input[raw], args.selected_only))
    generated, selected = Counter(), Counter()
    selected_routes = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for i, (task, (g, matches)) in enumerate(zip(tasks, pool.map(_count_file, tasks), strict=True), 1):
            raw, stage, _, rows, _ = task
            generated.update(g)
            selected.update(order for _, order in matches.values())
            selected["not_joined"] += len(rows) - len(matches)
            selected_routes.extend({"file": stage, "input": raw, "entry": entry, "parent": parent, "route": order,
                                    "event_entry": rows[entry]["event_entry"], "slot": rows[entry]["slot"]}
                                   for entry, (parent, order) in sorted(matches.items()))
            if i % 100 == 0 or i == len(tasks):
                print(f"Ordered recount: {i}/{len(tasks)} files", flush=True)
    if not args.selected_only:
        for pid in (511, -511, 531, -531):
            for mode, key in (("all", "direct_Kstar_gamma"), ("charged_Kpi", "direct_visible_Kstar_gamma")):
                if sum(n for (p, _, m), n in generated.items() if p == pid and m == mode) != full["signed_counts"][str(pid)][key]:
                    raise ValueError(f"incomplete ordered-chain recount for {pid} {mode}")
    if sum(selected.values()) != full["archived_truth_winners"]:
        raise ValueError("incomplete archived winner recount")
    result = {"source": str(args.census),
              "scope": "Pythia-8.306 ordered two-body topologies from existing records; Kstar-first is consistent with its explicit channel, photon-first with mode 31. Archived winner joins require physical file, raw entry and exact Stage-1 parent index. No exclusive efficiency or physical branching fraction inferred.",
              "generator_counts": [{"parent_pdg": p, "order": o, "daughter_selection": m, "count": n}
                                   for (p, o, m), n in sorted(generated.items())],
              "archived_truth_winners_by_order": dict(selected), "archived_winner_routes": selected_routes}
    args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
