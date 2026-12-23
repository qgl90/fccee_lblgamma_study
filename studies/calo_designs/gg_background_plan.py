#!/usr/bin/env python3
"""Inventory and task plan for the B0/Bs -> gamma gamma backgrounds.

This module does not generate events or fit anything.  It audits the local
pilot and 100k Stage-0/Stage-1 trees, records what is actually available, and
writes a machine-readable plan that the standalone website and the PI can
follow.  The frozen likelihood is never modified.
"""

import argparse
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PILOT = REPO / "outputs/studies/b2gammagamma_v5_calo_pilot/stage1"
MVA_PILOT = REPO / "outputs/studies/b2gammagamma_v5_mva_pilot/stage1"
PROD0 = REPO / "outputs/studies/b2gammagamma_v5_calo_100k/stage0"
PROD1 = REPO / "outputs/studies/b2gammagamma_v5_calo_100k/stage1"
DEFAULT_OUT = REPO / "docs/data/gg_background_plan_20261212.json"

MODES = {
    "bd2gammagamma": {"parent": "B0", "kind": "signal", "final": "gamma gamma", "chunks": 100},
    "bs2gammagamma": {"parent": "Bs", "kind": "signal", "final": "gamma gamma", "chunks": 100, "external_stage0": True},
    "bd2pi0pi0": {"parent": "B0", "kind": "feeddown", "final": "pi0 pi0", "chunks": 100},
    "bs2pi0pi0": {"parent": "Bs", "kind": "feeddown", "final": "pi0 pi0", "chunks": 100},
    "bd2pi0eta": {"parent": "B0", "kind": "feeddown", "final": "pi0 eta", "chunks": 100},
    "bs2pi0eta": {"parent": "Bs", "kind": "feeddown", "final": "pi0 eta", "chunks": 100},
    "bd2etaeta": {"parent": "B0", "kind": "feeddown", "final": "eta eta", "chunks": 100},
    "bs2etaeta": {"parent": "Bs", "kind": "feeddown", "final": "eta eta", "chunks": 100},
}

# The six neutral feed-down modes have a 1k Stage-1 pilot without MVA and a
# second 1k MVA-enabled pilot.  The 100k campaign has complete Stage 1 only for
# the two signals and B0 -> pi0 pi0; the other five need Stage 0 and Stage 1.
BACKGROUND_CLASSES = [
    {
        "id": "neutral_feeddown",
        "label": "Neutral B feed-down (two real photons)",
        "priority": "P0",
        "modes": ["B0/Bs -> pi0 pi0", "pi0 eta", "eta eta"],
        "current": "1k MVA pilot executed for all eight modes; 100k Stage 1 only for B0 -> pi0 pi0; 100k trees lack BDT features",
        "fit_role": "peaking templates under the B0/Bs peaks, normalised with measured BFs or 90% CL limits",
        "missing": "5 x 100k Stage 0/1, 100k MVA features, BDT/veto selection, per-window shapes, control regions",
    },
    {
        "id": "radiative_pseudoscalar",
        "label": "Radiative B -> pi0 gamma / eta gamma",
        "priority": "P1",
        "modes": ["B0 -> pi0 gamma", "Bs -> pi0 gamma", "B0 -> eta gamma", "Bs -> eta gamma"],
        "current": "not in config/radiative_bf_reference.json; no forced samples",
        "fit_role": "one real photon plus a pi0/eta photon pair; can peak near the signal when one photon is lost",
        "missing": "source PDG 2026 BFs, decay files, 1k pilots, 100k production, normalisation, cross-feed control",
    },
    {
        "id": "radiative_vector",
        "label": "Radiative vector / partially reconstructed",
        "priority": "P1",
        "modes": ["B0 -> K*0 gamma", "Bs -> phi gamma", "B0 -> rho0 gamma", "inclusive b -> s gamma / d gamma"],
        "current": "forced K* gamma and phi gamma samples exist for the K* gamma analysis, not as gamma gamma backgrounds",
        "fit_role": "one photon plus a soft photon or a mis-reconstructed neutral; partially reconstructed shoulder",
        "missing": "truth-labelled inclusive Zbb decomposition with a second photon; K pi gamma and K K gamma control regions; no forced-only yield",
    },
    {
        "id": "charm_light_misid",
        "label": "Charm, light-flavour, conversions and mis-ID",
        "priority": "P2",
        "modes": ["Z -> cc, ss, ud", "D*0 -> D0 gamma", "photon conversion", "neutral-hadron mis-ID", "ISR/FSR"],
        "current": "measured inclusive Zbb/Zcc/Zss/Zud yields; perfect photon ID; no conversion/mis-ID scenario",
        "fit_role": "combinatorial and broad peaking backgrounds; control-region constraints",
        "missing": "truth-labelled Zcc/Zss/Zud decomposition, conversion/mis-ID named scenarios, non-Z estimate",
    },
]

PRIORITY_ORDER = ["BG-1", "BG-9", "BG-2", "BG-3", "BG-7", "BG-4", "BG-5", "BG-8", "BG-6"]
WORK_PACKAGES = [
    {
        "id": "BG-1",
        "priority": "P0",
        "state": "implemented",
        "title": "Truth-label the inclusive Z -> qqbar candidates",
        "why": "The inclusive samples already contain radiative, partially reconstructed, charm and light-flavour fakes; truth ancestry can separate them without generating a forced decay that lacks the rest of the event.",
        "inputs": ["/tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet", "docs/data/gg_sm_reach_20261210.json"],
        "steps": [
            "Read candidate truth parent/grandparent PDG and MC links from the Stage-1 trees only after candidate construction.",
            "Assign one class per candidate: direct signal, pi0/eta feed-down, radiative, partially reconstructed, charm, light-flavour combinatorial, conversion/mis-ID, other.",
            "Produce per-flavour raw and expected yields in the B0 and Bs windows, with MC-stat errors and the denominator of every efficiency.",
            "Compare the class sums with the frozen total Z yield; any mismatch is a closure failure, not a new component.",
        ],
        "deliverables": ["docs/data/gg_background_decomposition_20261212.json", "class-by-class yields; templates remain BG-7"],
        "acceptance": ["truth used only for labels", "component sums close to frozen total", "raw and expected counts separated", "no forced-sample count used as an inclusive yield"],
    },
    {
        "id": "BG-9",
        "priority": "P1",
        "state": "implemented_not_frozen",
        "title": "Measure the explicit gg_ft_B_other tag on inclusive candidates",
        "why": "The frozen BDT already uses the ten gg_ft scores but has no explicit threshold. A measured threshold on the same candidates quantifies the additional Zud/charm rejection and its signal cost without a new detector sample.",
        "inputs": ["docs/data/gg_flavour_tag_background_20261212.json", "docs/data/gg_btag_reach_20261212.json", "frozen candidate cache"],
        "steps": [
            "Attach gg_ft_B_other and gg_ft_B_associated to every frozen inclusive candidate; use no truth in the threshold.",
            "Measure the tag efficiency per Z flavour, signal sample and pi0pi0 at each frozen BDT cut.",
            "Apply the measured efficiencies to frozen templates and rerun the E5 Fisher model with nuisance groups disabled.",
            "Use 3/n one-sided upper bounds where no candidate survives; never insert a central zero background.",
        ],
        "deliverables": ["docs/data/gg_flavour_tag_background_20261212.json", "docs/data/gg_btag_reach_20261212.json", "named tag scenario table"],
        "acceptance": ["no truth in tag", "zero survivors bounded", "frozen templates unchanged", "not presented as a new fit or frozen result"],
    },
    {
        "id": "BG-2",
        "priority": "P0",
        "state": "blocked_missing_stage0",
        "title": "Finish the five 100k neutral feed-down Stage-0 samples",
        "why": "The fit cannot add pi0 eta, eta eta or Bs pi0 pi0 shapes that do not exist at 100k. The 1k pilot is enough for acceptance checks, not for a likelihood template.",
        "inputs": ["config/studies/b2gammagamma_v5_calo_100k.yaml", "evtgen/Bs2Pi0Pi0.dec", "evtgen/Bd2Pi0Eta.dec", "evtgen/Bs2Pi0Eta.dec", "evtgen/Bd2EtaEta.dec", "evtgen/Bs2EtaEta.dec"],
        "steps": [
            "Run a bounded 1k Stage-0 smoke test for each missing mode and verify 1,000 generated events and a readable EDM4hep file.",
            "After PI approval, generate the five missing 100k Stage-0 modes into a new output root; do not overwrite the frozen campaign.",
            "Run Stage 1 with MVA features and the same candidate builder, then audit file counts, duplicate events and truth ancestry.",
        ],
        "deliverables": ["stage0/bs2pi0pi0", "stage0/bd2pi0eta", "stage0/bs2pi0eta", "stage0/bd2etaeta", "stage0/bs2etaeta", "stage1 equivalents with MVA features"],
        "acceptance": ["100/100 valid chunks per mode", "1,000 generated events per chunk", "candidate tree and MVA branches present", "no overwrite of b2gammagamma_v5_calo_100k"],
    },
    {
        "id": "BG-3",
        "priority": "P0",
        "state": "pilot_done_needs_100k",
        "title": "Apply the frozen BDT and named veto to every feed-down mode",
        "why": "Mass-only acceptance is not a likelihood input. The fit needs the same BDT and pi0/eta selection as the signal, measured on each mode and design.",
        "inputs": ["config/b2gammagamma_reco_v5_mva_calo_v3.json", "config/mode_bdt_features.json", "frozen gg model", "pi0_0p2_eta_1p0 veto"],
        "steps": [
            "Run the 1k MVA pilot first and verify the saved score agrees with the frozen model on common signal candidates.",
            "Extend to 100k only after the pilot closure; score all feed-down candidates without truth selection.",
            "Measure unique-event acceptance after BDT and veto in the B0/Bs windows and sidebands, per design, with binomial errors.",
            "Produce per-mode DSCB/KDE templates and a normalisation table; keep upper-limit modes as one-sided components.",
        ],
        "deliverables": ["per-design per-mode template JSON/root", "BDT/veto cutflow", "normalisation table with denominators"],
        "acceptance": ["score closure on common signal candidates", "no truth in selection", "per-window yields and shapes", "upper-limit and measured modes separated"],
    },
    {
        "id": "BG-4",
        "priority": "P1",
        "state": "needs_bf_and_generation",
        "title": "Add pi0 gamma and eta gamma radiative modes",
        "why": "These final states contain a real photon and a pi0/eta pair. They can peak when one photon is merged or lost, and they are not part of the six neutral feed-down modes.",
        "inputs": ["PDG 2026 B0/Bs -> pi0 gamma and eta gamma BFs (to lock)", "evtgen decay files (to write)"],
        "steps": [
            "Lock the measured branching fractions and uncertainties; do not use a limit as a central yield.",
            "Write forced decay files with pi0/eta -> gamma gamma and run 1k pilots; verify the two-photon topology and photon ancestry.",
            "After approval, produce 100k per mode, run Stage 1 with MVA features, and measure BDT/veto-selected yields per design.",
        ],
        "deliverables": ["reference entries and sources", "decay files", "1k pilot", "100k templates and yields"],
        "acceptance": ["BF provenance", "two-photon final state verified", "same candidate builder", "separate control region or shape component"],
    },
    {
        "id": "BG-5",
        "priority": "P1",
        "state": "needs_inclusive_decomposition",
        "title": "Resolve K* gamma, phi gamma, rho gamma and partially reconstructed fakes",
        "why": "A forced K* gamma or phi gamma decay has only one photon. It cannot by itself make a gamma gamma candidate; the second photon comes from the rest of the event. A forced-only yield would be physically wrong.",
        "inputs": ["inclusive Zbb candidates", "existing K* gamma/phi gamma samples for truth checks only", "K pi gamma and K K gamma control regions"],
        "steps": [
            "Use BG-1 to select candidates whose truth has a radiative vector parent and a second photon from the same event.",
            "Define a K pi gamma (or K K gamma) control region and a sideband in the gamma gamma mass.",
            "Only generate a dedicated sample if it contains the full final state including the second photon; otherwise keep the inclusive truth-labelled component.",
            "Add the component as a broad or partially reconstructed template, not as a peak under the signal.",
        ],
        "deliverables": ["radiative/partially reconstructed component templates", "control-region yields", "double-counting check against inclusive Zbb"],
        "acceptance": ["no forced one-photon sample used as a gamma gamma background", "control region closes", "component does not double count BG-1"],
    },
    {
        "id": "BG-6",
        "priority": "P2",
        "state": "needs_named_scenarios",
        "title": "Constrain charm, light-flavour, conversions, mis-ID and non-Z",
        "why": "The frozen model assumes perfect photon ID and equal light-flavour veto efficiency. These are scenario assumptions, not measurements.",
        "inputs": ["inclusive Zcc/Zss/Zud candidates", "Stage-1 photon/MC links", "sidebands", "non-Z generator samples if available"],
        "steps": [
            "Measure the light-flavour fake rate and the pi0/eta veto efficiency separately in Zbb, Zcc, Zss and Zud control regions.",
            "Add a named photon-conversion and neutral-hadron mis-ID scenario; do not silently keep perfect ID.",
            "Estimate ISR/FSR and e+e- -> gamma gamma in the fit window from generator truth or a dedicated sample.",
        ],
        "deliverables": ["light-flavour scale-factor table", "mis-ID/conversion scenario", "non-Z yield bound"],
        "acceptance": ["no truth selection", "control-region closure", "scenario separated from the frozen baseline"],
    },
    {
        "id": "BG-7",
        "priority": "P0",
        "state": "bg1_ready_after_bg3",
        "title": "Integrate components into the simultaneous fit, one group at a time",
        "why": "The E5 pilot closes only with the frozen four components. Adding every background at once would hide double counting and fit pathologies.",
        "inputs": ["docs/data/gg_simultaneous_fit_20261212.json", "BG-1 and BG-3 outputs"],
        "steps": [
            "Recover the frozen closure with all new components disabled.",
            "Add neutral feed-down, then radiative/partially reconstructed, then charm/light/mis-ID, each with its own normalisation and shape.",
            "Add control-region constraints and correlations; keep measured BFs and upper limits distinct.",
            "Run bias, coverage and closure toys; never quote a nuisance-enabled 5 sigma as the frozen baseline.",
        ],
        "deliverables": ["extended simultaneous-fit JSON", "component ladders", "control-region closure", "toy validation"],
        "acceptance": ["frozen closure preserved", "no double counting", "all components normalised", "toy failures reported"],
    },
    {
        "id": "BG-8",
        "priority": "P1",
        "state": "needs_regenerated_sample",
        "title": "Replace the hypothesis-only detector response prior",
        "why": "The E3 truth-level closure and the E5 response nuisance are not a detector calibration. A regenerated alternative is needed before a detector-systematics claim.",
        "inputs": ["one named alternative Delphes card", "same events as reference", "E3 closure"],
        "steps": [
            "Generate or re-Delphes a representative sample for one alternative in addition to the reference.",
            "Measure the energy scale, core width and tail shape on the same events; separate global scale from event-by-event response.",
            "Replace the 0.1% scale / 10% resolution hypotheses with measured priors, or keep them explicit as a scenario.",
        ],
        "deliverables": ["regenerated closure JSON", "validated response covariance", "E5 nuisance update"],
        "acceptance": ["same-event closure", "tails not fitted when statistics-limited", "no reweighted plot presented as regenerated"],
    },
]


def _files(path):
    return sorted(Path(path).glob("*.root"))


def scan_stage1(path, modes=MODES):
    import uproot

    out = {}
    for mode in modes:
        files = _files(Path(path) / mode)
        generated = entries = rows = 0
        keys = set()
        for f in files:
            with uproot.open(f) as src:
                generated += int(src["eventsProcessed"].value)
                tree = src["events"]
                entries += tree.num_entries
                keys.update(tree.keys())
                if "event_entry" in tree:
                    rows += len(tree["event_entry"].array(library="awkward"))
        out[mode] = {
            "files": len(files),
            "generated": generated,
            "candidate_tree_entries": entries,
            "candidate_rows": rows,
            "has_mva": any(k.startswith("gg_mva_") or "score" in k.lower() for k in keys),
            "keys": len(keys),
        }
    return out


def scan_stage0(path, modes=MODES):
    out = {}
    for mode in modes:
        chunks = _files(Path(path) / mode / "chunks")
        out[mode] = {"files": len(chunks)}
    return out


def _status(mode, stage0, stage1, expected):
    if MODES[mode].get("external_stage0"):
        if stage1["files"] == 0:
            return "missing_stage1"
        if stage1["files"] < expected:
            return "partial_stage1"
        return "signal_external_stage0" if not stage1["has_mva"] else "ready"
    if stage0["files"] == 0:
        return "missing_stage0"
    if stage1["files"] == 0:
        return "missing_stage1"
    if stage1["files"] < expected:
        return "partial_stage1"
    return "stage1_no_mva" if not stage1["has_mva"] else "ready"


def build_plan():
    pilot = scan_stage1(PILOT)
    mva_pilot = scan_stage1(MVA_PILOT)
    prod0 = scan_stage0(PROD0)
    prod1 = scan_stage1(PROD1)
    inventory = {}
    for mode, meta in MODES.items():
        inventory[mode] = {
            **meta,
            "pilot": pilot.get(mode, {}),
            "mva_pilot": mva_pilot.get(mode, {}),
            "stage0": prod0.get(mode, {}),
            "stage1": prod1.get(mode, {}),
            "production_status": _status(mode, prod0.get(mode, {"files": 0}), prod1.get(mode, {"files": 0}), meta["chunks"]),
        }
    missing = [m for m, v in inventory.items() if v["production_status"] == "missing_stage0"]
    return {
        "schema_version": 1,
        "name": "gg_background_plan_20261212",
        "updated": "2026-12-12",
        "status": "bg1_and_mva_pilot_done_remaining_backgrounds_open",
        "purpose": "Inventory and prioritised execution plan for the missing B0/Bs -> gamma gamma feed-down and specific-background components.",
        "frozen_baseline": "docs/data/gg_sm_reach_20261210.json",
        "e3_checkpoint": "docs/data/gg_detector_response_20261212.json",
        "e5_checkpoint": "docs/data/gg_simultaneous_fit_20261212.json",
        "bg1_checkpoint": "docs/data/gg_background_decomposition_20261212.json",
        "mva_pilot_checkpoint": "docs/data/gg_mva_pilot_validation_20261212.json",
        "inventory": inventory,
        "missing_stage0_modes": missing,
        "background_classes": BACKGROUND_CLASSES,
        "work_packages": WORK_PACKAGES,
        "priority_order": PRIORITY_ORDER,
        "normalisation": {
            "formula": "N_i = 2 N_Z B(Z->bb) f_h B(h->X_i) prod_j B(daughter_j->final_j) epsilon_i",
            "epsilon": "unique generated events surviving candidate construction, BDT and veto with its denominator",
            "limits": "a 90% CL input gives an upper-limit yield, never a central measured yield",
            "forced": "a forced decay count is not an inclusive Z->bb yield",
        },
        "control_regions": [
            "low mass 4.0-4.6 GeV and high mass 6.0-6.5 GeV in the gamma gamma mass",
            "B0 and Bs windows separately, with the other window as a cross-feed check",
            "K pi gamma / K K gamma sidebands for radiative vector and partially reconstructed fakes",
            "light-flavour-enriched sidebands selected by the same BDT but not by truth",
        ],
        "limitations": [
            "the inventory is local/EOS at 2026-12-12 and must be refreshed before execution",
            "the 1k pilot has no BDT features or scores",
            "the 100k campaign has no MVA features in the Stage-1 trees",
            "the E5 pilot has no control region or new peaking component",
            "a forced one-photon radiative decay cannot model a gamma gamma background by itself",
            "no truth field may enter the selection",
        ],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    plan = build_plan()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(plan, indent=1, sort_keys=False) + "\n")
    print(f"wrote {args.out}")
    for mode, info in plan["inventory"].items():
        stage0 = info["stage0"].get("files", 0)
        stage1 = info["stage1"].get("files", 0)
        print(f"{mode:16s} stage0={stage0:3d} stage1={stage1:3d} {info['production_status']}")


if __name__ == "__main__":
    main()
