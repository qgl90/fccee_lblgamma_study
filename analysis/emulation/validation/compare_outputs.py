"""Branch-by-branch comparison of two sets of run_chains.sh outputs:  compare_outputs.py REF_DIR NEW_DIR

Events are matched on input_entry. Every branch of the reference must exist and be identical (NaN = NaN); extra
branches in the new file are listed. Exit code 1 on any difference.
"""
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot


def same(a, b):
    if a.fields:
        return all(same(a[f], b[f]) for f in a.fields)
    while a.ndim > 1:
        if b.ndim != a.ndim or not ak.all(ak.num(a) == ak.num(b)):
            return False
        a, b = ak.flatten(a), ak.flatten(b)
    a, b = ak.to_numpy(a), ak.to_numpy(b)
    return np.array_equal(a, b, equal_nan=a.dtype.kind == "f")


ref_dir, new_dir = map(Path, sys.argv[1:3])
bad = False
for ref_path in sorted(ref_dir.glob("*.root")):
    new_path = new_dir / ref_path.name
    if not new_path.is_file():
        print(f"{ref_path.stem:14s} MISSING"); bad = True; continue
    r, n = uproot.open(ref_path), uproot.open(new_path)
    if "events" not in r or "events" not in n or not r["events"].num_entries:
        ok = ("events" in r and r["events"].num_entries) == ("events" in n and n["events"].num_entries)
        print(f"{ref_path.stem:14s} empty in reference; {'same' if ok else 'DIFFERENT'}"); bad |= not ok; continue
    r, n = r["events"], n["events"]
    names = r.keys(recursive=False)
    a, b = r.arrays(names), n.arrays([k for k in names if k in n.keys(recursive=False)])
    a, b = a[ak.argsort(a.input_entry)], b[ak.argsort(b.input_entry)]
    lost = [k for k in names if k not in b.fields]
    differ = [k for k in names if k in b.fields and (len(a) != len(b) or not same(a[k], b[k]))]
    extra = sorted(set(n.keys(recursive=False)) - set(names))
    print(f"{ref_path.stem:14s} events {len(a)} / {len(b)}, {len(names)} branches, lost {len(lost)}, "
          f"different {len(differ)}, new {len(extra)}", (lost + differ)[:8])
    bad |= bool(lost or differ or len(a) != len(b))
sys.exit(bad)
