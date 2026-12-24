"""Read per-design Kπγ mass controls from existing forced Stage-1 tuples."""
import awkward as ak
import numpy as np
import uproot

from kstar_mass_fit import KSTAR_MASS


def winners(mass, kpi, lo, hi, *, kpi_half_window=None):
    """Candidate slot with m(Kπ) nearest K*, among masses inside the fit window."""
    valid = (lo < mass) & (mass < hi)
    distance = abs(kpi-KSTAR_MASS)
    if kpi_half_window is not None:
        valid = valid & (distance < kpi_half_window)
    distance = ak.mask(distance, valid)
    return ak.singletons(ak.argmin(distance, axis=1, mask_identity=True))


def read_signal(directory, design_names, edges, *, keep_masses=False, kpi_half_window=None):
    files = sorted(directory.glob("chunk_*.root"))
    if not files:
        raise FileNotFoundError(f"no Stage-1 chunks in {directory}")
    branches = {d: "bk_mass" if d == "nominal" else f"bk_mass_calo_{d}" for d in design_names}
    counts = {d: np.zeros(len(edges)-1, dtype=int) for d in branches}
    wrong = dict.fromkeys(branches, 0)
    within = dict.fromkeys(branches, 0)
    manifest = []
    masses = {d: [] for d in branches} if keep_masses else None
    input_events = candidate_events = 0
    for file in files:
        with uproot.open(file) as f:
            n = int(f["eventsProcessed"].member("fVal"))
            t = f["events"]
            a = t.arrays(["bk_kst_mass", "bk_truth_matched", "bk_hypothesis_correct", *branches.values()])
            input_events += n
            candidate_events += t.num_entries
            manifest.append({"file": file.name, "uuid": str(f.file.uuid), "events_processed": n,
                             "candidate_events": t.num_entries})
        for d, key in branches.items():
            m = a[key]
            chosen = winners(m, a.bk_kst_mass, edges[0], edges[-1], kpi_half_window=kpi_half_window)
            within[d] += int(ak.sum(ak.num(chosen)))
            match = a.bk_truth_matched[chosen] == 1
            mass = ak.to_numpy(ak.flatten(m[chosen][match]))
            counts[d] += np.histogram(mass, bins=edges)[0]
            if keep_masses:
                masses[d].append(mass)
            wrong[d] += int(ak.sum(a.bk_hypothesis_correct[chosen][match] != 1))
    result = {"input_events": input_events, "candidate_events": candidate_events, "files": manifest,
            "counts": {d: h.tolist() for d, h in counts.items()},
            "winners_in_window": within, "matched_winners": {d: int(h.sum()) for d, h in counts.items()},
            "wrong_assignment_winners": wrong}
    if keep_masses:
        result["masses"] = {d: np.concatenate(parts) for d, parts in masses.items()}
    return result
