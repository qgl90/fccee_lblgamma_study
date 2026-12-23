#!/usr/bin/env python3
"""E2 pilot audit of neutral-B feed-down acceptance and normalisation.

The input is the eight-mode, 1,000-event-per-mode Stage-1 pilot in
``outputs/studies/b2gammagamma_v5_calo_pilot/stage1``.  It has no BDT score or
BDT-feature branches.  This module therefore measures only candidate
acceptance in a mass region, using unique generated events as the denominator.
It does not apply a BDT cut, a pi0/eta veto, or a physical background model.

Feed-down acceptance uses every candidate in the forced sample, matching the
frozen B0 -> pi0 pi0 treatment.  ``gg_truth_matched`` is not an acceptance
requirement: the truth label requires both photons to share a B-meson parent,
which is false by construction for B -> pi0/eta pi0/eta.  For the two
B -> gamma gamma samples both all-candidate and truth-matched acceptances are
reported; only the latter is the signal efficiency.

The branching-fraction chain is explicit:

    N(B -> f -> gamma gamma gamma gamma) = N(B) * B(B -> f)
        * B(pi0 -> gamma gamma)**n_pi0 * B(eta -> gamma gamma)**n_eta
        * epsilon_mass.

The forced EvtGen files already contain pi0/eta -> gamma gamma, so their
forced branching fractions must not be used again.  Modes with only a 90% CL
limit produce upper-limit yields, never central measured yields.

Usage:
  myenv/bin/python studies/calo_designs/gg_feeddown_audit.py \
      --stage1-dir outputs/studies/b2gammagamma_v5_calo_pilot/stage1 \
      --reference config/radiative_bf_reference.json \
      --production-scenarios docs/data/gg_normalization_scenarios_20261211.json \
      --out docs/data/gg_feeddown_pilot_20261211.json \
      --fig studies/calo_designs/figures/gg_feeddown_pilot.png
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

RANGE = (4.6, 6.0)
REGIONS = {
    "fit": RANGE,
    "low_sideband": (4.0, 4.6),
    "high_sideband": (6.0, 6.5),
}
DESIGNS = {
    "nominal": "gg_mass",
    "idea_delphes": "gg_mass_calo_idea_delphes",
    "idea_crystal": "gg_mass_calo_idea_crystal",
    "cld": "gg_mass_calo_cld",
    "allegro": "gg_mass_calo_allegro",
    "grainita": "gg_mass_calo_grainita",
    "best": "gg_mass_calo_best",
}
MODES = {
    "bd2gammagamma": {
        "parent": "B0", "final_state": "gamma gamma",
        "reference_key": "B0_gammagamma", "n_pi0": 0, "n_eta": 0,
        "role": "signal",
    },
    "bs2gammagamma": {
        "parent": "Bs", "final_state": "gamma gamma",
        "reference_key": "Bs_gammagamma", "n_pi0": 0, "n_eta": 0,
        "role": "signal",
    },
    "bd2pi0pi0": {
        "parent": "B0", "final_state": "pi0 pi0",
        "reference_key": "B0_pi0pi0", "n_pi0": 2, "n_eta": 0,
        "role": "feeddown",
    },
    "bs2pi0pi0": {
        "parent": "Bs", "final_state": "pi0 pi0",
        "reference_key": "Bs_pi0pi0", "n_pi0": 2, "n_eta": 0,
        "role": "feeddown",
    },
    "bd2pi0eta": {
        "parent": "B0", "final_state": "pi0 eta",
        "reference_key": "B0_etapi0", "n_pi0": 1, "n_eta": 1,
        "role": "feeddown",
    },
    "bs2pi0eta": {
        "parent": "Bs", "final_state": "pi0 eta",
        "reference_key": "Bs_etapi0", "n_pi0": 1, "n_eta": 1,
        "role": "feeddown",
    },
    "bd2etaeta": {
        "parent": "B0", "final_state": "eta eta",
        "reference_key": "B0_etaeta", "n_pi0": 0, "n_eta": 2,
        "role": "feeddown",
    },
    "bs2etaeta": {
        "parent": "Bs", "final_state": "eta eta",
        "reference_key": "Bs_etaeta", "n_pi0": 0, "n_eta": 2,
        "role": "feeddown",
    },
}
MISSING_DESIGNS = (
    "cld_ang0p8", "cld_ang4", "allegro_ang0p8", "allegro_ang4")


def in_region(values, region):
    """Frozen fit convention: strict lower and upper mass boundaries."""
    values = np.asarray(values, dtype=float)
    return (values > region[0]) & (values < region[1])


def unique_count(values):
    return int(np.unique(np.asarray(values, dtype=np.uint64)).size)


def binomial_errors(successes, total, z=1.0):
    """Standard error and central Wilson interval for a binomial fraction.

    ``z=1`` gives the Wilson 68.27% interval.  The standard error is retained
    as the simple propagation input; both are explicit in the JSON.
    """
    n = int(total)
    k = int(successes)
    if n <= 0 or k < 0 or k > n:
        raise ValueError("binomial counts must satisfy 0 <= successes <= total")
    p = k / n
    standard = math.sqrt(p * (1.0 - p) / n)
    z2 = z * z
    denominator = 1.0 + z2 / n
    centre = (p + z2 / (2.0 * n)) / denominator
    half = z * math.sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n)) / denominator
    return {
        "efficiency": p,
        "mc_stat_standard_error": standard,
        "wilson_68": {"lower": max(0.0, centre - half),
                       "upper": min(1.0, centre + half)},
    }


def branching_input(reference, mode):
    """Return measured central/error or a 90% CL upper limit, never both."""
    info = MODES[mode]
    entry = reference["modes"][info["reference_key"]]
    b_pi0 = float(reference["B_pi0_gg"]["value"])
    b_eta = float(reference["B_eta_gg"]["value"])
    chain = b_pi0 ** info["n_pi0"] * b_eta ** info["n_eta"]
    result = {
        "parent": info["parent"],
        "final_state": info["final_state"],
        "reference_key": info["reference_key"],
        "source": entry.get("source"),
        "n_pi0_to_gg": info["n_pi0"],
        "n_eta_to_gg": info["n_eta"],
        "B_pi0_gg": b_pi0,
        "B_eta_gg": b_eta,
        "pseudoscalar_chain_factor": chain,
    }
    if "value" in entry:
        value = float(entry["value"])
        error = float(entry.get("error", 0.0))
        result.update({
            "kind": "measurement",
            "B_B_to_f": value,
            "B_B_to_f_error": error,
            "B_effective": value * chain,
            "B_effective_error": error * chain,
        })
    elif "limit" in entry:
        limit = float(entry["limit"])
        result.update({
            "kind": "upper_limit_90cl",
            "B_B_to_f_limit_90cl": limit,
            "B_effective_limit_90cl": limit * chain,
        })
    else:
        raise ValueError(f"no measured value or limit for {mode}")
    return result


def truth_topology(arrays):
    """Diagnose photon ancestry without using it as an acceptance cut."""
    p1 = np.asarray(arrays["gg_photon1_parent_pdg"], dtype=np.int64)
    p2 = np.asarray(arrays["gg_photon2_parent_pdg"], dtype=np.int64)
    m1 = np.asarray(arrays["gg_photon1_matched"], dtype=bool)
    m2 = np.asarray(arrays["gg_photon2_matched"], dtype=bool)
    both = m1 & m2
    a1, a2 = np.abs(p1), np.abs(p2)
    return {
        "candidate_rows": int(len(p1)),
        "both_photons_truth_matched": int(np.count_nonzero(both)),
        "parent_pi0_pi0": int(np.count_nonzero(both & (a1 == 111) & (a2 == 111))),
        "parent_pi0_eta_or_eta_pi0": int(np.count_nonzero(
            both & (((a1 == 111) & (a2 == 221)) |
                   ((a1 == 221) & (a2 == 111))))),
        "parent_eta_eta": int(np.count_nonzero(both & (a1 == 221) & (a2 == 221))),
        "parent_B0_or_Bs": int(np.count_nonzero(
            both & (a1 == a2) & ((a1 == 511) | (a1 == 531)))),
        "gg_truth_matched": int(np.count_nonzero(
            np.asarray(arrays["gg_truth_matched"], dtype=bool))),
    }


def _region_acceptance(event, mask, generated):
    accepted = unique_count(event[mask])
    return {
        "candidate_rows": int(np.count_nonzero(mask)),
        "accepted_events": accepted,
        **binomial_errors(accepted, generated),
    }


def measure_arrays(arrays, generated):
    """Measure candidate-row and unique-event acceptance for one sample."""
    event = np.asarray(arrays["event_entry"], dtype=np.uint64)
    matched = np.asarray(arrays["gg_truth_matched"], dtype=bool)
    if not (len(event) == len(matched) ==
            len(np.asarray(arrays["gg_photon1_parent_pdg"]))):
        raise ValueError("candidate branches are not aligned")
    result = {
        "generated": int(generated),
        "candidate_tree_entries": unique_count(event),
        "candidate_rows": int(len(event)),
        "truth": truth_topology(arrays),
        "mass_acceptance": {},
        "truth_matched_mass_acceptance": {},
    }
    for design, branch in DESIGNS.items():
        if branch not in arrays:
            continue
        masses = np.asarray(arrays[branch], dtype=float)
        if len(masses) != len(event):
            raise ValueError(f"{branch} is not aligned with event_entry")
        design_result = {"branch": branch, "regions": {}}
        matched_result = {"branch": branch, "regions": {}}
        for region_name, region in REGIONS.items():
            mask = in_region(masses, region)
            entry = _region_acceptance(event, mask, generated)
            accepted_arrays = {
                key: np.asarray(arrays[key])[mask]
                for key in ("gg_photon1_parent_pdg",
                            "gg_photon2_parent_pdg",
                            "gg_photon1_matched",
                            "gg_photon2_matched",
                            "gg_truth_matched")
            }
            entry["truth_topology_candidate_rows"] = truth_topology(
                accepted_arrays)
            design_result["regions"][region_name] = entry
            matched_result["regions"][region_name] = _region_acceptance(
                event, mask & matched, generated)
        result["mass_acceptance"][design] = design_result
        result["truth_matched_mass_acceptance"][design] = matched_result
    return result


def read_sample(path, tree="events"):
    """Read one Stage-1 file and measure all available mass hypotheses."""
    import awkward as ak
    import uproot

    path = Path(path)
    with uproot.open(path) as source:
        if tree not in source:
            raise KeyError(f"{path} has no {tree!r} tree")
        generated = int(source["eventsProcessed"].value)
        events_selected = int(source["eventsSelected"].value)
        branches = ["event_entry", "gg_mass", "gg_truth_matched",
                    "gg_photon1_parent_pdg", "gg_photon2_parent_pdg",
                    "gg_photon1_matched", "gg_photon2_matched"]
        branches += list(DESIGNS.values())
        available = set(source[tree].keys())
        missing = [name for name in branches if name not in available]
        required = set(branches[:7])
        if required.intersection(missing):
            raise KeyError(
                f"{path} lacks required branches "
                f"{sorted(required.intersection(missing))}")
        arrays = source[tree].arrays(
            [name for name in branches if name in available], library="ak")
        counts = ak.to_numpy(ak.num(arrays["gg_mass"]))
        event_entries = ak.to_numpy(arrays["event_entry"])
        if len(event_entries) != events_selected:
            raise ValueError(
                f"{path}: eventsSelected={events_selected} but tree has "
                f"{len(event_entries)} entries")
        flat = {
            "event_entry": np.repeat(event_entries, counts),
        }
        for name in arrays.fields:
            if name == "event_entry":
                continue
            flat[name] = ak.to_numpy(ak.flatten(arrays[name], axis=1))
        measured = measure_arrays(flat, generated)
        measured["path"] = str(path)
        measured["eventsProcessed"] = generated
        measured["eventsSelected"] = events_selected
        measured["missing_mass_branches"] = sorted(
            set(DESIGNS.values()) - available)
        if measured["candidate_rows"] != int(np.sum(counts)):
            raise ValueError(f"{path}: flattened candidate count mismatch")
        if measured["candidate_tree_entries"] != events_selected:
            raise ValueError(
                f"{path}: eventsSelected={events_selected} but unique "
                f"event_entry={measured['candidate_tree_entries']}")
        return measured


def production_yields(reference, scenarios):
    """Frozen/sourced parent yields, kept as distinct named scenarios."""
    n_z = float(reference["N_Z"])
    two = float(reference["two_b_hadrons"])
    frozen = {
        "N_B0": n_z * float(reference["B_Zbb"]) * two
                * float(reference["f_d"]["value"]),
        "N_Bs": n_z * float(reference["B_Zbb"]) * two
                * float(reference["f_s"]["value"]),
        "status": "frozen repository convention",
    }
    out = {"frozen_20261210": frozen}
    if scenarios:
        for name, entry in scenarios.get("production_scenarios", {}).items():
            if name == "frozen_20261210":
                continue
            out[name] = {
                "N_B0": entry["N_B0"],
                "N_Bs": entry["N_Bs"],
                "status": entry.get("status", "named scenario"),
            }
    return out


def normalized_yields(reference, productions, measurements):
    """Mass-only expected yields, with measured and limit modes separated."""
    feeddown = [mode for mode, info in MODES.items()
                if info["role"] == "feeddown"]
    branching = {mode: branching_input(reference, mode) for mode in feeddown}
    out = {}
    for scenario, production in productions.items():
        scenario_out = {}
        for mode in feeddown:
            bf = branching[mode]
            n_parent = production["N_B0" if bf["parent"] == "B0"
                                else "N_Bs"]
            mode_out = {
                "branching_kind": bf["kind"],
                "parent_yield": n_parent,
                "designs": {},
            }
            for design in DESIGNS:
                if design not in measurements[mode]["mass_acceptance"]:
                    continue
                eff = measurements[mode]["mass_acceptance"][design][
                    "regions"]["fit"]
                entry = {"efficiency": eff["efficiency"]}
                if bf["kind"] == "measurement":
                    central = n_parent * bf["B_effective"] * eff["efficiency"]
                    bf_error = (n_parent * bf["B_effective_error"]
                                * eff["efficiency"])
                    mc_error = (n_parent * bf["B_effective"]
                                * eff["mc_stat_standard_error"])
                    entry.update({
                        "expected_yield": central,
                        "branching_error": bf_error,
                        "efficiency_mc_stat_error": mc_error,
                        "total_independent_error": math.hypot(bf_error, mc_error),
                    })
                else:
                    entry["expected_yield_90cl_upper"] = (
                        n_parent * bf["B_effective_limit_90cl"]
                        * eff["efficiency"])
                mode_out["designs"][design] = entry
            scenario_out[mode] = mode_out
        out[scenario] = scenario_out
    return branching, out


def run(args):
    reference = json.loads(Path(args.reference).read_text())
    scenarios = None
    if args.production_scenarios:
        scenarios = json.loads(Path(args.production_scenarios).read_text())
    measurements = {}
    for mode in MODES:
        path = Path(args.stage1_dir) / mode / "chunk_0.root"
        if not path.exists():
            raise FileNotFoundError(path)
        measurements[mode] = read_sample(path)
    productions = production_yields(reference, scenarios)
    branching, yields = normalized_yields(reference, productions, measurements)
    result = {
        "schema_version": 1,
        "name": "gg_feeddown_pilot_20261211",
        "status": "pilot_mass_acceptance_only_not_a_likelihood_input",
        "purpose": (
            "Measure unique-event mass-window acceptance for the eight forced "
            "1k modes; preserve measured/upper-limit feed-down normalisation. "
            "No BDT score/features exist in this pilot."),
        "inputs": {
            "stage1_dir": str(args.stage1_dir),
            "reference": str(args.reference),
            "production_scenarios": str(args.production_scenarios),
        },
        "definitions": {
            "mass_regions_gev": REGIONS,
            "mass_boundary": "strict lower and upper, as frozen gg_sm_reach.py",
            "denominator": "eventsProcessed = 1000 generated decays per forced mode",
            "acceptance": "unique event_entry with at least one candidate in region",
            "feeddown_acceptance": "all forced-sample candidates; no truth-match requirement",
            "signal_efficiency": "truth-matched B0/Bs -> gamma gamma only",
            "bdt_cut": None,
            "pi0_eta_veto": None,
            "veto_scenario": None,
            "physical_yield_warning": (
                "Expected yields use mass-only acceptance. They are not BDT-selected "
                "yields and must not be inserted into the frozen likelihood."),
            "missing_design_masses": list(MISSING_DESIGNS),
        },
        "branching_fractions": branching,
        "production_scenarios": productions,
        "measurements": measurements,
        "normalized_mass_only_yields": yields,
        "limitations": [
            "One 1,000-event chunk per mode; acceptance has percent-level MC statistics.",
            "No BDT score or BDT features: BDT-cut feed-down efficiency is unmeasured.",
            "No pi0/eta veto is applied; pi0_0p2_eta_1p0 remains unendorsed.",
            "Only nominal and six emulated masses exist; the four angular variants are absent.",
            "Candidate-tree builder counters cover only events passing the output filter; "
            "the full generated-event stage cutflow is not recoverable from these tuples.",
            "Sidebands are diagnostic regions, not fitted control-region normalisations.",
            "The five non-B0-pi0pi0 feed-down modes are absent from the 100k sample.",
            "Non-Z, photon-misID/conversion, radiative and partially reconstructed "
            "modes are not included in this pilot measurement.",
        ],
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {out}")
    for mode in MODES:
        nominal = measurements[mode]["mass_acceptance"]["nominal"]["regions"]["fit"]
        truth = measurements[mode]["truth"]["gg_truth_matched"]
        print(f"{mode:16s} generated={measurements[mode]['generated']:4d} "
              f"candidate_events={measurements[mode]['candidate_tree_entries']:4d} "
              f"fit_events={nominal['accepted_events']:4d} "
              f"eff={nominal['efficiency']:.4f} "
              f"+-{nominal['mc_stat_standard_error']:.4f} "
              f"gg_truth_matched_rows={truth}")
    return result


def plot(result, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    designs = list(DESIGNS)
    modes = [mode for mode in MODES if MODES[mode]["role"] == "feeddown"]
    fig, ax = plt.subplots(figsize=(10, 5.5))
    x = np.arange(len(designs))
    width = 0.8 / len(modes)
    for index, mode in enumerate(modes):
        rows = [result["measurements"][mode]["mass_acceptance"][d]["regions"]["fit"]
                for d in designs]
        ax.bar(x + (index - (len(modes) - 1) / 2) * width,
               [r["efficiency"] for r in rows], width,
               yerr=[r["mc_stat_standard_error"] for r in rows],
               label=f"{MODES[mode]['parent']} → {MODES[mode]['final_state']}",
               capsize=2)
    ax.set_xticks(x)
    ax.set_xticklabels(designs, rotation=20)
    ax.set_ylabel("unique-event acceptance in 4.6–6.0 GeV")
    ax.set_title("E2 pilot: mass-only feed-down acceptance (1,000 generated decays/mode)")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    print("wrote", path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage1-dir", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--production-scenarios")
    parser.add_argument("--out", required=True)
    parser.add_argument("--fig")
    args = parser.parse_args()
    result = run(args)
    if args.fig:
        plot(result, args.fig)


if __name__ == "__main__":
    main()