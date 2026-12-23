#!/usr/bin/env python3
"""Count generator-level K*γ chains on exactly the archived central Zbb inputs."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import multiprocessing
from pathlib import Path

from numba import njit
import numpy as np
import uproot

from kstar_bd_rate_audit import ARCHIVE, REPO, STATUS, TRAINING, archived_input_map, winners
from radiative_central_truth_audit import FIELDS

BRANCHES = [FIELDS[0], *FIELDS[-3:]]
SPECIES = (511, 521, 531, 541, 5122, 5132, 5232, 5332)
MODES = ("terminal", "gamma_in_direct_daughters", "direct_partons_gamma",
         "direct_phi_gamma", "direct_charged_Kpi_gamma", "direct_Kstar_gamma",
         "direct_visible_Kstar_gamma", "extra_daughters_visible_Kstar_gamma")


@njit(cache=True)
def count_chains(pid, offsets, begin, end, links, link_offsets):
    # The relationships are event-relative. Accumulate vectorized buffers with
    # absolute offsets but never read across event boundaries.
    counts = np.zeros((len(SPECIES), 2, len(MODES)), dtype=np.int64)
    rare = []
    for event in range(len(offsets) - 1):
        base, stop = offsets[event], offsets[event + 1]
        link = link_offsets[event]
        for i in range(base, stop):
            a = abs(pid[i])
            species = -1
            for j in range(len(SPECIES)):
                if a == SPECIES[j]:
                    species = j
                    break
            if species < 0:
                continue
            sign = int(pid[i] < 0)
            lo, hi = link + begin[i], link + end[i]
            terminal, g, kstar, phi, nk, npi, nq = True, 0, -1, 0, 0, 0, 0
            for idx in range(lo, hi):
                child = base + links[idx]
                if child < base or child >= stop:
                    raise ValueError("daughter index outside its event")
                p = abs(pid[child])
                if p == a:
                    terminal = False
                    break
                if p == 22:
                    g += 1
                elif p == 313:
                    kstar = child
                elif p == 333:
                    phi += 1
                elif p == 321:
                    nk = pid[child]
                elif p == 211:
                    npi = pid[child]
                elif 1 <= p <= 6:
                    nq += 1
            if not terminal:
                continue
            c = counts[species, sign]
            c[0] += 1
            if g == 0 or a not in (511, 531):
                continue
            c[1] += 1
            n = hi - lo
            c[2] += n == 3 and nq == 2 and g == 1
            c[3] += n == 2 and phi == 1
            c[4] += n == 3 and nk * npi < 0
            if kstar < 0:
                continue
            direct = n == 2  # one direct K* and one direct photon
            c[5] += direct
            k_lo, k_hi = link + begin[kstar], link + end[kstar]
            visible = False
            if k_hi - k_lo == 2:
                child1, child2 = base + links[k_lo], base + links[k_lo + 1]
                if not (base <= child1 < stop and base <= child2 < stop):
                    raise ValueError("Kstar daughter outside its event")
                p1, p2 = pid[child1], pid[child2]
                s = 1 if pid[kstar] > 0 else -1
                visible = ((p1 == 321 * s and p2 == -211 * s) or (p2 == 321 * s and p1 == -211 * s))
            c[6] += direct and visible
            c[7] += not direct and visible
            if direct or visible:
                rare.append((event, i - base, pid[i], pid[kstar], direct, visible))
    return counts, rare


def buffers(array):
    layout = array.layout
    return layout.content.data, layout.offsets.data


def scan(path, stop=None):
    with uproot.open(path, array_cache=None) as f:
        t = f["events"]
        a = t.arrays(BRANCHES, entry_stop=stop, how=tuple)
        entries = t.num_entries
    pdg, offsets = buffers(a[0])
    begin, bo = buffers(a[1])
    end, eo = buffers(a[2])
    links, lo = buffers(a[3])
    if not (np.array_equal(offsets, bo) and np.array_equal(offsets, eo)):
        raise ValueError("inconsistent per-event particle array sizes")
    counts, rare = count_chains(pdg, offsets, begin, end, links, lo)
    return {"entries": entries, "scanned": len(a[0]), "counts": counts.tolist(), "chains": rare}


def scan_job(path, checkpoint, signature):
    final = checkpoint / (Path(path).stem + ".json")
    if final.exists():
        result = json.loads(final.read_text())
        if result["input"] != path or result["signature"] != signature or result["scanned"] != result["entries"]:
            raise ValueError(f"incompatible checkpoint: {final}")
        return result
    result = {"input": path, "signature": signature, **scan(path)}
    tmp = final.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    tmp.replace(final)
    return result


def summarize(results, archive, mapping):
    scanned = sum(r["scanned"] for r in results)
    if scanned != archive["events_processed"] or len(results) != archive["files"]:
        raise ValueError(f"incomplete archive coverage: {len(results)} files, {scanned} entries")
    counts = np.sum([r["counts"] for r in results], axis=0)
    by_species = {str(s * q): {m: int(n) for m, n in zip(MODES, counts[i, j], strict=True)}
                  for i, s in enumerate(SPECIES) for j, q in enumerate((1, -1))}
    by_event = {s: set() for s in (511, 531)}
    sign_pairs = Counter()
    for r in results:
        for entry, _, pdg, kstar, direct, visible in r["chains"]:
            if direct and visible:
                by_event[abs(pdg)].add((r["input"], entry))
                sign_pairs[f"{pdg}->{kstar}"] += 1
    bd = by_event[511]
    selected = winners(archive["records"], mapping)
    truth_any = {(mapping[r["file"]], r["central_entry"]) for r in archive["records"] if r["class"] == "signal"}
    truth_win = {k for k, r in selected.items() if r["class"] == "signal"}
    return {
        "scope": "Pre-reconstruction MCParticle census of the full exact 440-file archive slice, both charges. Topologies are generator records, not physical branching fractions or generator channel tags.",
        "branches": BRANCHES, "input_events": scanned, "bd_terminal": int(counts[0, :, 0].sum()),
        "bs_terminal": int(counts[2, :, 0].sum()), "listed_b_hadrons": int(counts[:, :, 0].sum()),
        "signed_counts": by_species, "direct_visible_sign_pairs": dict(sign_pairs),
        "events_with_bd_direct_visible": len(bd), "events_with_bs_direct_visible": len(by_event[531]),
        "archived_truth_any": len(truth_any), "archived_truth_winners": len(truth_win),
        "archived_truth_any_joined_on_file_and_raw_entry": len(truth_any & bd),
        "archived_truth_winners_joined_on_file_and_raw_entry": len(truth_win & bd),
        "archived_truth_winners_without_direct_visible_chain": [
            [Path(path).name, entry] for path, entry in sorted(truth_win - bd)],
        "split_caveat": "Full input exposure. The archived 25% test labels are hashed on MT Stage-1 output event_entry, not physical input entry. Join only stored survivors; no test assignment for unselected generated events.",
        "files": sorted([{"input": r["input"], "events": r["scanned"],
                         "direct_visible": [sum(c[6] for c in r["counts"][i]) for i in (0, 2)]}
                         for r in results], key=lambda r: r["input"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--status", type=Path, default=REPO / STATUS)
    parser.add_argument("--pilot", type=int, choices=range(1, 1001), metavar="1..1000")
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    a, t = (json.loads((REPO / p).read_text()) for p in (ARCHIVE, TRAINING))
    mapping = archived_input_map(a, t, args.status)
    paths = list(mapping.values())
    if args.pilot:
        result = {"input": paths[0], **scan(paths[0], args.pilot)}
    else:
        if not args.checkpoint or args.workers < 1:
            parser.error("the full census requires --checkpoint and a positive worker count")
        args.checkpoint.mkdir(parents=True, exist_ok=True)
        signature = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        # Compile before forking to avoid concurrent JIT/cache initialization.
        scan(paths[0], 1)
        results = []
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            jobs = [pool.submit(scan_job, path, args.checkpoint, signature) for path in paths]
            for task in as_completed(jobs):
                results.append(task.result())
                if len(results) % 20 == 0 or len(results) == len(paths):
                    print(f"{len(results)}/{len(paths)} files; {sum(r['scanned'] for r in results):,} events", flush=True)
        result = {"script_sha256": signature, **summarize(results, a, mapping)}
    args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
