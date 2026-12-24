#!/usr/bin/env python3
"""Generator-level audit of the forced B+ -> l+ nu gamma three-body PHSP samples.

Reads Stage 0 EDM4hep `events` trees produced (scripts/produce_chunk.sh, IDEA
card) from evtgen/Bplus2eNuGammaPHSP.dec or evtgen/Bplus2muNuGammaPHSP.dec,
finds every complete generated B+/- -> l+/- nu gamma chain, and records the
four-vectors, B rest-frame energies, q^2, m^2(l gamma) and lepton angle of each
chain. Everything here is MC truth: a generator validation and a kinematics
reference for later reconstruction studies, not a physical rate, branching
fraction or photon spectrum.

Phase-space caveat
------------------
PHSP has a flat Dalitz density, so dN/dE_gamma* ~ E_gamma (1 - m_l^2/q^2) with
q^2 = m_B^2 - 2 m_B E_gamma (massless photon). That shape, and every fraction of
events above a photon-energy threshold, is a property of the generated phase
space, not of B+ -> l+ nu gamma. A structure-dependent model dGamma/dE_gamma*
dE_l* can be applied as a per-event weight, because each table row carries the
complete set of decay variables.

Conventions (repeated in the JSON, with units)
----------------------------------------------
Four-vectors are (E, px, py, pz) in GeV, in the lab frame, reconstructed from the
stored momentum and mass as E = sqrt(|p|^2 + m^2). Energies marked *_star are
in the B rest frame, obtained by boosting with the recorded B four-vector.
  q^2                 (p_l + p_nu)^2                          [GeV^2]
  m^2(l gamma)        (p_l + p_gamma)^2, m(l gamma) its sqrt   [GeV^2, GeV]
  cos_theta_l         charged lepton direction in the l-nu rest frame against
                      the l-nu flight direction in the B rest frame
                      (= -p_gamma, B rest frame)
  cos_theta_l_photonaxis
                      the same angle against +p_gamma: exactly -cos_theta_l
  cos_theta_gamma_lep opening angle of photon and charged lepton in B rest frame
  b_production_vertex_*  B production point [mm], truth only (never an analysis input;
                         this interface leaves the decay point empty)

Usage
-----
  myenv/bin/python studies/bplus_lnugamma/signal_kinematics.py \
      --sample bplus2enugamma_phsp=outputs/.../bplus2enugamma_phsp_nev500_chunk0_IDEA_edm4hep.root \
      --sample bplus2munugamma_phsp=outputs/.../bplus2munugamma_phsp_nev500_chunk0_IDEA_edm4hep.root \
      --output-dir outputs/studies/bplus_lnugamma_phsp_pilot/kinematics
Exit status is nonzero if a hard generator invariant fails (missing complete
chains, charge-conjugation mismatch, extra decay daughters, four-momentum or
q^2 closure, kinematic limit violation).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from collections import Counter
from pathlib import Path

import numpy as np

B_PDG = 521
LEPTON_CHANNEL = {11: "e", 13: "mu"}
NEUTRINO_PDG = {"e": 12, "mu": 14}
PHOTON_PDG = 22
LEPTON_MASS = {"e": 0.00051099895, "mu": 0.1056583755}
EVT_PDL_B_MASS = 5.27926          # evtgen/evt.pdl, reference only
DEFAULT_THRESHOLDS = (0.5, 1.0, 1.5, 2.0)
SIGNAL_THRESHOLD = 1.0            # GeV, the study's signal photon threshold

# EDM4hep MCParticle branches (Particle#0 = parents, Particle#1 = daughters).
BRANCHES = (
    "Particle/Particle.PDG",
    "Particle/Particle.generatorStatus",
    "Particle/Particle.mass",
    "Particle/Particle.momentum.x",
    "Particle/Particle.momentum.y",
    "Particle/Particle.momentum.z",
    "Particle/Particle.vertex.x",
    "Particle/Particle.vertex.y",
    "Particle/Particle.vertex.z",
    "Particle/Particle.parents_begin",
    "Particle/Particle.parents_end",
    "Particle/Particle.daughters_begin",
    "Particle/Particle.daughters_end",
    "Particle#0/Particle#0.index",
    "Particle#1/Particle#1.index",
)

COLUMNS = (
    "input_file", "event_entry", "chain_slot", "chains_in_event", "b_pdg",
    "b_index", "lepton_index", "neutrino_index", "photon_index",
    "b_E", "b_px", "b_py", "b_pz", "l_E", "l_px", "l_py", "l_pz",
    "nu_E", "nu_px", "nu_py", "nu_pz", "g_E", "g_px", "g_py", "g_pz",
    "egamma_star", "elepton_star", "eneutrino_star", "q2", "m2_lgamma",
    "m_lgamma", "m2_nugamma", "cos_theta_l", "cos_theta_l_photonaxis",
    "cos_theta_gamma_lep", "b_production_vertex_x", "b_production_vertex_y",
    "b_production_vertex_z",
    # additive provenance columns (after the schema sent to the main agent)
    "lepton_pdg", "neutrino_pdg", "sample", "channel", "b_generator_status",
)


# ---------------------------------------------------------------- kinematics
def four(px: float, py: float, pz: float, mass: float) -> np.ndarray:
    """(E, px, py, pz) from momentum components and the stored mass."""
    px, py, pz, mass = float(px), float(py), float(pz), float(mass)
    return np.array([math.sqrt(px * px + py * py + pz * pz + mass * mass), px, py, pz])


def invariant2(p4) -> float:
    e, px, py, pz = (float(x) for x in p4)
    return e * e - px * px - py * py - pz * pz


def mass(p4) -> float:
    return math.sqrt(max(invariant2(p4), 0.0))


def unit(v) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    norm = float(np.linalg.norm(v))
    return v / norm if norm > 0.0 else v


def boost_to_rest(p4, parent) -> np.ndarray:
    """Boost p4 into the rest frame of `parent` (active boost by -beta_parent)."""
    p4 = np.asarray(p4, dtype=float)
    parent = np.asarray(parent, dtype=float)
    beta = -parent[1:] / parent[0]                 # boost velocity of the rest frame
    beta2 = float(beta @ beta)
    if beta2 <= 0.0:
        return p4.copy()
    gamma = 1.0 / math.sqrt(1.0 - beta2)
    dot = float(beta @ p4[1:])
    spatial = p4[1:] + ((gamma - 1.0) * dot / beta2 + gamma * p4[0]) * beta
    return np.array([gamma * (p4[0] + dot), spatial[0], spatial[1], spatial[2]])


def chain_observables(b, lepton, neutrino, photon) -> dict:
    """Rest-frame energies, q^2, pair masses and angles of one l-nu-gamma chain."""
    lnu = lepton + neutrino
    q2 = invariant2(lnu)
    m2_lgamma = invariant2(lepton + photon)
    m2_ngamma = invariant2(neutrino + photon)
    b_rest_l = boost_to_rest(lepton, b)
    b_rest_nu = boost_to_rest(neutrino, b)
    b_rest_g = boost_to_rest(photon, b)
    lepton_in_lnu = boost_to_rest(lepton, lnu)[1:]
    gamma_dir = unit(boost_to_rest(photon, lnu)[1:])
    norm = float(np.linalg.norm(lepton_in_lnu))
    cos_l = -float(lepton_in_lnu @ gamma_dir) / norm if norm > 0.0 else float("nan")
    cos_opening = float(unit(b_rest_l[1:]) @ unit(b_rest_g[1:]))
    return {
        "egamma_star": float(b_rest_g[0]),
        "elepton_star": float(b_rest_l[0]),
        "eneutrino_star": float(b_rest_nu[0]),
        "q2": q2,
        "m2_lgamma": m2_lgamma,
        "m_lgamma": math.sqrt(m2_lgamma) if m2_lgamma > 0.0 else 0.0,
        "m2_nugamma": m2_ngamma,
        "cos_theta_l": cos_l,
        "cos_theta_l_photonaxis": -cos_l,
        "cos_theta_gamma_lep": cos_opening,
    }


def phsp_density(e_gamma: float, b_mass: float, lepton_mass: float) -> float:
    """dN/dE_gamma for flat three-body PHSP (massless photon; exact in E)."""
    q2 = b_mass * b_mass - 2.0 * b_mass * e_gamma
    if e_gamma <= 0.0 or q2 <= lepton_mass * lepton_mass:
        return 0.0
    return e_gamma * (1.0 - lepton_mass * lepton_mass / q2)


def _phsp_cdf_grid(b_mass, lepton_mass, points=20001):
    """Midpoint-rule PHSP CDF on [0, endpoint]; exact for the massless density."""
    endpoint = (b_mass * b_mass - lepton_mass * lepton_mass) / (2.0 * b_mass)
    grid = np.linspace(0.0, endpoint, points)
    midpoints = 0.5 * (grid[1:] + grid[:-1])
    density = np.array([phsp_density(e, b_mass, lepton_mass) for e in midpoints])
    cdf = np.concatenate(([0.0], np.cumsum(density * np.diff(grid))))
    return grid, midpoints, density, cdf / cdf[-1]


def phsp_cdf(e_gamma, b_mass, lepton_mass):
    """Exact PHSP CDF at E_gamma (vectorised through interpolation)."""
    grid, _, _, cdf = _phsp_cdf_grid(b_mass, lepton_mass)
    return np.interp(np.asarray(e_gamma, dtype=float), grid, cdf, left=0.0, right=1.0)


def ks_pvalue(distance: float, n: int) -> float:
    """Asymptotic two-sided Kolmogorov-Smirnov p-value."""
    if n <= 0 or distance <= 0.0:
        return 1.0
    lam = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * distance
    series = sum((-1) ** (k - 1) * math.exp(-2.0 * k * k * lam * lam) for k in range(1, 101))
    return min(1.0, max(0.0, 2.0 * series))


def ks_test(values, cdf) -> dict:
    x = np.sort(np.asarray(values, dtype=float))
    n = x.size
    if n < 2:
        return {"n": int(n), "D": None, "p": None}
    f = np.asarray(cdf(x), dtype=float)
    ranks = np.arange(1, n + 1, dtype=float)
    d = float(max(np.max(ranks / n - f), np.max(f - (ranks - 1.0) / n)))
    return {"n": int(n), "D": d, "p": ks_pvalue(d, n)}


def _mean_se(values):
    x = np.asarray(values, dtype=float)
    if x.size == 0:
        return None, None
    return float(x.mean()), float(x.std(ddof=1) / math.sqrt(x.size)) if x.size > 1 else 0.0


def _fraction(values, threshold: float):
    x = np.asarray(values, dtype=float)
    n = x.size
    if n == 0:
        return {"n_above": 0, "n": 0, "fraction": None, "fraction_se": None}
    above = int(np.count_nonzero(x > threshold))
    fraction = above / n
    return {"n_above": above, "n": n, "fraction": fraction,
            "fraction_se": math.sqrt(fraction * (1.0 - fraction) / n)}


# ------------------------------------------------------------------- reading
def _source(path) -> str:
    p = str(path)
    if os.path.exists(p):
        return p
    if p.startswith("/eos/"):
        return "root://eoslhcb.cern.ch/" + p
    return p


def _sha256(path):
    try:
        digest = hashlib.sha256()
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
        return digest.hexdigest()
    except OSError:
        return None


def _read(path, max_events):
    import uproot  # local import: the kinematics helpers stay dependency free

    with uproot.open(_source(path), handler=uproot.source.file.MultithreadedFileSource) as root:
        tree = root["events"]
        total = tree.num_entries
        arrays = tree.arrays(list(BRANCHES), entry_stop=max_events, library="ak")
    return arrays, total


def _event_chains(arrays, event, counters, signatures, parents):
    """Complete B+/- -> l nu gamma chains of one event, as row fragments."""
    pdg = arrays["Particle/Particle.PDG"][event].to_list()
    status = arrays["Particle/Particle.generatorStatus"][event].to_list()
    masses = arrays["Particle/Particle.mass"][event]
    px = arrays["Particle/Particle.momentum.x"][event]
    py = arrays["Particle/Particle.momentum.y"][event]
    pz = arrays["Particle/Particle.momentum.z"][event]
    ex = arrays["Particle/Particle.vertex.x"][event].to_list()
    ey = arrays["Particle/Particle.vertex.y"][event].to_list()
    ez = arrays["Particle/Particle.vertex.z"][event].to_list()
    pfirst = arrays["Particle/Particle.parents_begin"][event].to_list()
    plast = arrays["Particle/Particle.parents_end"][event].to_list()
    first = arrays["Particle/Particle.daughters_begin"][event].to_list()
    last = arrays["Particle/Particle.daughters_end"][event].to_list()
    didx = arrays["Particle#1/Particle#1.index"][event].to_list()
    pidx = arrays["Particle#0/Particle#0.index"][event].to_list()

    def daughters(i):
        return [didx[k] for k in range(first[i], last[i])]

    chains = []
    for index, code in enumerate(pdg):
        if abs(code) != B_PDG:
            continue
        counters["b_parents"] += 1
        j, hops = index, 0
        # A single same-PDG daughter is an oscillation/duplicate wrapper.
        while hops < 4:
            d = daughters(j)
            if len(d) == 1 and pdg[d[0]] == pdg[j]:
                j, hops = d[0], hops + 1
                continue
            break
        d = daughters(j)
        if not d:
            counters["b_without_daughters"] += 1
            continue
        signature = tuple(sorted(pdg[k] for k in d))
        leptons = [k for k in d if abs(pdg[k]) in LEPTON_CHANNEL]
        neutrinos = [k for k in d if abs(pdg[k]) in (12, 14)]
        photons = [k for k in d if pdg[k] == PHOTON_PDG]
        if len(d) != 3 or len(leptons) != 1 or len(neutrinos) != 1 or len(photons) != 1:
            signatures[signature] += 1
            # Only l/nu/gamma daughters and still not a three-body chain means
            # radiation we did not request (there is no PHOTOS keyword); any
            # other content is a normal inclusive decay of the second B+/B-.
            if all(abs(p) in (11, 13, 12, 14, PHOTON_PDG) for p in signature):
                counters["unexpected_signal_like_daughters"] += 1
            else:
                counters["other_b_decays"] += 1
            continue
        counters["complete_b_decays"] += 1
        lepton, neutrino, photon = leptons[0], neutrinos[0], photons[0]
        sign = 1 if code > 0 else -1
        channel = LEPTON_CHANNEL[abs(pdg[lepton])]
        if pdg[lepton] != -sign * (11 if channel == "e" else 13):
            counters["charge_conjugation_violations"] += 1
        if pdg[neutrino] != sign * NEUTRINO_PDG[channel]:
            counters["neutrino_conjugation_violations"] += 1
        counters[f"chains_{channel}"] += 1
        counters["chains_b_plus" if sign > 0 else "chains_b_minus"] += 1
        counters[f"b_status_{status[j]}"] += 1
        parent_codes = sorted({pdg[pidx[k]] for k in range(pfirst[j], plast[j])})
        parents[" ".join(str(c) for c in parent_codes) if parent_codes else "none"] += 1

        b = four(px[j], py[j], pz[j], masses[j])
        lepton4 = four(px[lepton], py[lepton], pz[lepton], masses[lepton])
        neutrino4 = four(px[neutrino], py[neutrino], pz[neutrino], masses[neutrino])
        photon4 = four(px[photon], py[photon], pz[photon], masses[photon])
        total = lepton4 + neutrino4 + photon4
        counters["max_energy_residual"] = max(
            counters["max_energy_residual"], abs(float(total[0] - b[0])))
        counters["max_momentum_residual"] = max(
            counters["max_momentum_residual"],
            float(np.linalg.norm(total[1:] - b[1:])))
        m2b = invariant2(total)
        counters["max_mass_residual"] = max(
            counters["max_mass_residual"], abs(math.sqrt(max(m2b, 0.0)) - mass(b)))

        obs = chain_observables(b, lepton4, neutrino4, photon4)
        # Closure identities and kinematic limits (float32 momenta: ~1e-6 GeV).
        counters["max_q2_relation_residual"] = max(
            counters["max_q2_relation_residual"],
            abs(obs["q2"] - (m2b - 2.0 * math.sqrt(max(m2b, 0.0)) * obs["egamma_star"])))
        lepton_mass = masses[lepton]
        counters["max_pair_sum_residual"] = max(
            counters["max_pair_sum_residual"],
            abs(obs["q2"] + obs["m2_lgamma"] + obs["m2_nugamma"] - m2b
                - float(lepton_mass) ** 2))
        endpoint = (m2b - float(lepton_mass) ** 2) / (2.0 * math.sqrt(max(m2b, 0.0)))
        if obs["egamma_star"] < -1e-4 or obs["egamma_star"] > endpoint + 1e-4:
            counters["photon_energy_limit_violations"] += 1
        if obs["q2"] < float(lepton_mass) ** 2 - 1e-4:
            counters["q2_limit_violations"] += 1
        for key in ("cos_theta_l", "cos_theta_l_photonaxis", "cos_theta_gamma_lep"):
            if not (-1.0 - 1e-9 <= obs[key] <= 1.0 + 1e-9):
                counters["angle_limit_violations"] += 1
                break

        row = {
            "b_pdg": code, "b_index": index, "lepton_index": lepton,
            "neutrino_index": neutrino, "photon_index": photon,
            "lepton_pdg": pdg[lepton], "neutrino_pdg": pdg[neutrino],
            "channel": channel, "b_generator_status": status[j],
            "b_production_vertex_x": ex[j], "b_production_vertex_y": ey[j], "b_production_vertex_z": ez[j],
        }
        for prefix, vector in (("b", b), ("l", lepton4), ("nu", neutrino4), ("g", photon4)):
            for name, value in zip(("E", "px", "py", "pz"), vector):
                row[f"{prefix}_{name}"] = float(value)
        row.update(obs)
        chains.append(row)
    return chains


def analyse_sample(label, path, max_events):
    arrays, total = _read(path, max_events)
    counters = Counter({
        "max_energy_residual": 0.0, "max_momentum_residual": 0.0,
        "max_mass_residual": 0.0, "max_q2_relation_residual": 0.0,
        "max_pair_sum_residual": 0.0,
    })
    signatures, parents = Counter(), Counter()
    rows, events_with_chain, chain_multiplicity = [], 0, Counter()
    n_events = len(arrays["Particle/Particle.PDG"])
    for event in range(n_events):
        chains = _event_chains(arrays, event, counters, signatures, parents)
        if chains:
            events_with_chain += 1
            chain_multiplicity[len(chains)] += 1
        for slot, row in enumerate(chains):
            row.update({"input_file": str(path), "event_entry": event,
                        "chain_slot": slot, "chains_in_event": len(chains),
                        "sample": label})
            rows.append(row)
    record = {
        "sample": label,
        "input_file": str(path),
        "input_sha256": _sha256(path),
        "events_in_tree": int(total),
        "processed_events": int(n_events),
        "events_with_complete_chain": events_with_chain,
        "events_without_complete_chain": int(n_events - events_with_chain),
        "chains_per_event_histogram": {str(k): v for k, v in sorted(chain_multiplicity.items())},
        "b_parents": counters["b_parents"],
        "b_without_daughters": counters["b_without_daughters"],
        "complete_b_decays": counters["complete_b_decays"],
        "other_b_decays": counters["other_b_decays"],
        "unexpected_signal_like_daughters": counters["unexpected_signal_like_daughters"],
        "non_complete_b_decay_signatures": {
            " ".join(str(c) for c in sig) if sig else "(no daughters)": n
            for sig, n in signatures.most_common(20)},
        "chains_by_channel": {ch: counters[f"chains_{ch}"] for ch in LEPTON_CHANNEL.values()},
        "chains_b_plus": counters["chains_b_plus"],
        "chains_b_minus": counters["chains_b_minus"],
        "chains_by_b_generator_status": {
            str(k)[len("b_status_"):]: v
            for k, v in sorted(counters.items()) if k.startswith("b_status_")},
        "chains_by_b_parent_pdg": dict(parents.most_common(20)),
        "charge_conjugation_violations": counters["charge_conjugation_violations"],
        "neutrino_conjugation_violations": counters["neutrino_conjugation_violations"],
        "max_energy_residual_gev": counters["max_energy_residual"],
        "max_momentum_residual_gev": counters["max_momentum_residual"],
        "max_mass_residual_gev": counters["max_mass_residual"],
        "max_q2_relation_residual_gev2": counters["max_q2_relation_residual"],
        "max_pair_sum_residual_gev2": counters["max_pair_sum_residual"],
        "photon_energy_limit_violations": counters["photon_energy_limit_violations"],
        "q2_limit_violations": counters["q2_limit_violations"],
        "angle_limit_violations": counters["angle_limit_violations"],
    }
    return record, rows


# ---------------------------------------------------------------- summaries
def channel_summary(rows, threshold_values):
    if not rows:
        return {"chains": 0}
    egamma = np.array([r["egamma_star"] for r in rows])
    b_daughters = np.array([math.sqrt(max(r["b_E"] ** 2 - r["b_px"] ** 2
                                         - r["b_py"] ** 2 - r["b_pz"] ** 2, 0.0)) for r in rows])
    b_mass = float(np.mean(b_daughters))
    lepton_mass = float(np.mean([LEPTON_MASS[r["channel"]] for r in rows]))
    mean, se = _mean_se(egamma)
    grid, midpoints, density, _ = _phsp_cdf_grid(b_mass, lepton_mass)
    weights = density * np.diff(grid)
    analytic_mean = float(np.sum(midpoints * weights) / np.sum(weights))
    out = {
        "chains": len(rows),
        "b_mass_from_daughters_mean_gev": b_mass,
        "lepton_mass_gev": lepton_mass,
        "egamma_star_mean_gev": mean,
        "egamma_star_mean_se_gev": se,
        "egamma_star_mean_phsp_expectation_gev": analytic_mean,
        "egamma_star_min_gev": float(egamma.min()),
        "egamma_star_max_gev": float(egamma.max()),
        "elepton_star_mean_gev": _mean_se([r["elepton_star"] for r in rows])[0],
        "eneutrino_star_mean_gev": _mean_se([r["eneutrino_star"] for r in rows])[0],
        "q2_mean_gev2": _mean_se([r["q2"] for r in rows])[0],
        "q2_min_gev2": float(min(r["q2"] for r in rows)),
        "m2_lgamma_mean_gev2": _mean_se([r["m2_lgamma"] for r in rows])[0],
        "m_lgamma_min_gev": float(min(r["m_lgamma"] for r in rows)),
        "cos_theta_l_mean": _mean_se([r["cos_theta_l"] for r in rows])[0],
        "egamma_star_ks_vs_phsp": ks_test(egamma, lambda x: phsp_cdf(x, b_mass, lepton_mass)),
        "cos_theta_l_ks_vs_uniform": ks_test(
            [r["cos_theta_l"] for r in rows], lambda x: 0.5 * (np.asarray(x, dtype=float) + 1.0)),
        "thresholds": {},
    }
    for threshold in threshold_values:
        observed = _fraction(egamma, threshold)
        expected = float(1.0 - phsp_cdf(threshold, b_mass, lepton_mass))
        out["thresholds"][f"{threshold:g}"] = {
            **observed,
            "phsp_expectation": expected,
            "phsp_expected_above": expected * len(rows),
            "observed_over_phsp": (observed["fraction"] / expected
                                   if observed["fraction"] is not None and expected > 0 else None),
        }
    return out


def grouped_summaries(rows):
    """Threshold counts over all chains, per lepton flavour, and per charge."""
    groups = {"all": rows}
    for channel in LEPTON_CHANNEL.values():
        groups[channel] = [r for r in rows if r["channel"] == channel]
        groups[f"{channel}+"] = [r for r in rows
                                 if r["channel"] == channel and r["b_pdg"] > 0]
        groups[f"{channel}-"] = [r for r in rows
                                 if r["channel"] == channel and r["b_pdg"] < 0]
    out = {}
    for name, subset in groups.items():
        if subset:
            out[name] = channel_summary(subset, DEFAULT_THRESHOLDS)
    return out


# ------------------------------------------------------------------- plots
def write_plots(rows, output_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    written = []
    channels = sorted({r["channel"] for r in rows})
    fig, axes = plt.subplots(1, len(channels), figsize=(5.6 * len(channels), 4.2),
                             layout="constrained", squeeze=False)
    for axis, channel in zip(axes[0], channels):
        values = np.array([r["egamma_star"] for r in rows if r["channel"] == channel])
        b_mass = float(np.mean([math.sqrt(max(r["b_E"] ** 2 - r["b_px"] ** 2 - r["b_py"] ** 2
                                             - r["b_pz"] ** 2, 0.0))
                                for r in rows if r["channel"] == channel]))
        endpoint = (b_mass ** 2 - LEPTON_MASS[channel] ** 2) / (2.0 * b_mass)
        bins = np.linspace(0.0, endpoint, 26)
        axis.hist(values, bins=bins, density=True, color="#174a72", alpha=.75,
                  label=f"generated ({len(values)} chains)")
        grid = np.linspace(1e-4, endpoint * 0.999, 400)
        density = np.array([phsp_density(e, b_mass, LEPTON_MASS[channel]) for e in grid])
        axis.plot(grid, density / np.trapezoid(density, grid), color="#c65c28", linewidth=2,
                  label="three-body PHSP")
        axis.axvline(SIGNAL_THRESHOLD, color="#555555", linestyle=":", linewidth=1.2)
        fraction = float(np.count_nonzero(values > SIGNAL_THRESHOLD)) / values.size
        axis.text(.02, .98, f"B$^\\pm\\to${channel}$^\\pm\\nu\\gamma$ PHSP\n"
                            f"$E_\\gamma^*>1$ GeV: {fraction:.3f}",
                  transform=axis.transAxes, va="top", fontsize=9,
                  bbox={"facecolor": "white", "edgecolor": "#dddddd", "alpha": .9})
        axis.set(xlabel=r"generated $E_\gamma^*$ [GeV]", ylabel="density / GeV",
                 title="B rest-frame photon energy")
        axis.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.86))
        axis.grid(alpha=.18)
    path = Path(output_dir) / "egamma_star.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    written.append(str(path))

    fig, axes = plt.subplots(1, len(channels), figsize=(5.6 * len(channels), 4.2),
                             layout="constrained", squeeze=False)
    for axis, channel in zip(axes[0], channels):
        values = np.array([r["cos_theta_l"] for r in rows if r["channel"] == channel])
        bins = np.linspace(-1.0, 1.0, 21)
        axis.hist(values, bins=bins, density=True, color="#174a72", alpha=.75,
                  label=f"generated ({len(values)} chains)")
        axis.axhline(0.5, color="#c65c28", linewidth=2, label="flat (PHSP)")
        ks = ks_test(values, lambda x: 0.5 * (np.asarray(x, dtype=float) + 1.0))
        axis.text(.02, .98, f"KS vs flat: D={ks['D']:.3f}, p={ks['p']:.3f}",
                  transform=axis.transAxes, va="top", fontsize=9,
                  bbox={"facecolor": "white", "edgecolor": "#dddddd", "alpha": .9})
        axis.set(xlabel=r"$\cos\theta_l$ (lepton vs $\ell\nu$ flight, $\ell\nu$ rest frame)",
                 ylabel="density", title="Lepton angle convention check")
        axis.legend(frameon=False, loc="lower right")
        axis.grid(alpha=.18)
    path = Path(output_dir) / "cos_theta_l.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    written.append(str(path))
    return written


# --------------------------------------------------------------------- main
def _parse_sample(text):
    if "=" in text:
        label, path = text.split("=", 1)
        return label, path
    return Path(text).stem, text


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", action="append", required=True, metavar="NAME=PATH",
                        help="Stage 0 EDM4hep events file; repeatable")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--max-events", type=int,
                        help="read at most this many events per input (bounded validation)")
    args = parser.parse_args()
    if args.max_events is not None and args.max_events <= 0:
        parser.error("--max-events must be positive")

    samples, all_rows = {}, []
    for text in args.sample:
        label, path = _parse_sample(text)
        if not Path(_source(path)).exists() and not str(path).startswith(("/eos/", "root://")):
            parser.error(f"input not found: {path}")
        record, rows = analyse_sample(label, path, args.max_events)
        samples[label] = record
        all_rows.extend(rows)

    per_sample = {}
    for label, record in samples.items():
        rows = [r for r in all_rows if r["sample"] == label]
        record["kinematics"] = grouped_summaries(rows)
        per_sample[label] = record["kinematics"]

    combined_channels = grouped_summaries(all_rows)

    hard_failures = []
    for label, record in samples.items():
        if record["complete_b_decays"] == 0:
            hard_failures.append(f"{label}: no complete B+/- -> l nu gamma chain")
        if record["charge_conjugation_violations"] or record["neutrino_conjugation_violations"]:
            hard_failures.append(f"{label}: charge-conjugation mismatch")
        if record["unexpected_signal_like_daughters"]:
            hard_failures.append(f"{label}: {record['unexpected_signal_like_daughters']} B+/- decay(s) "
                                 "have daughters other than exactly l + nu + gamma")
        for key in ("max_energy_residual_gev", "max_momentum_residual_gev", "max_mass_residual_gev"):
            if record[key] > 1e-3:
                hard_failures.append(f"{label}: four-momentum closure {key}={record[key]:.3g}")
        for key in ("max_q2_relation_residual_gev2", "max_pair_sum_residual_gev2"):
            if record[key] > 1e-3:
                hard_failures.append(f"{label}: kinematic closure {key}={record[key]:.3g}")
        for key in ("photon_energy_limit_violations", "q2_limit_violations", "angle_limit_violations"):
            if record[key]:
                hard_failures.append(f"{label}: {record[key]} {key}")

    result = {
        "audit": "B+/- -> l+/- nu gamma three-body PHSP Stage 0 generator kinematics",
        "created": __import__("datetime").datetime.now().astimezone().isoformat(timespec="seconds"),
        "repo_revision": _git_revision(),
        "scenario": {
            "decay_files": ["evtgen/Bplus2eNuGammaPHSP.dec", "evtgen/Bplus2muNuGammaPHSP.dec"],
            "model": "PHSP (flat three-body Dalitz density)",
            "photos": "final-state QED radiation is disabled for the signal decay by the "
                      "global decay-file directive on line 1 of both decay files (this "
                      "stack radiates every decay by default); the signal line requests "
                      "none and the generated final state is exactly l + nu + gamma",
            "forced_fraction": 1.0,
            "forced_fraction_is_physical_branching_fraction": False,
            "photon_spectrum_is_physical": False,
            "production_card": "cards/p8_ee_Zbb_ecm91_EVTGEN.cmd (Z -> b bbar)",
            "delphes_card": "cards/card_IDEA.tcl",
        },
        "conventions": {
            "units": "GeV, GeV^2, mm for vertices",
            "four_vector_order": "(E, px, py, pz), lab frame, E = sqrt(|p|^2 + m^2)",
            "energies_star": "B rest frame, boosted with the recorded B four-vector",
            "q2": "(p_l + p_nu)^2",
            "m2_lgamma": "(p_l + p_gamma)^2",
            "cos_theta_l": "angle of the charged lepton against the negative photon direction, "
                           "with both boosted into the l-nu rest frame",
            "cos_theta_l_photonaxis": "same angle against +p_gamma; identically -cos_theta_l",
            "cos_theta_gamma_lep": "photon-lepton opening angle in the B rest frame",
            "b_production_vertex": "B production point from EDM4hep Particle.vertex [mm]; this "
                                   "interface leaves the decay point (endpoint) empty, so no truth "
                                   "decay vertex exists; truth only",
            "generator_status": "the forced-signal marker (Pythia status 95/96) is not written by "
                                "this interface: complete-chain B entries carry status 2",
            "truth_only": "all entries are generator quantities; none is an analysis input",
            "event_entry": "Stage 0 events-tree entry; equals Stage 1 input_entry when Stage 1 "
                           "runs with STAGE1_INPUT_ENTRY=1",
        },
        "phase_space_caveat": (
            "The generated E_gamma* density is E_gamma (1 - m_l^2/q^2) with "
            "q^2 = m_B^2 - 2 m_B E_gamma, i.e. a flat three-body Dalitz density. The shape, the "
            "mean and every E_gamma* threshold fraction below describe the PHSP scenario only. "
            "A structure-dependent dGamma/(dE_gamma* dE_l*) can be applied as a per-event weight "
            "to these rows, but no rate, branching fraction or form-factor information follows "
            "from this sample."),
        "signal_threshold_gev": SIGNAL_THRESHOLD,
        "samples": samples,
        "kinematics": {"per_sample": per_sample, "combined": combined_channels},
        "hard_checks": {"failed": hard_failures, "ok": not hard_failures},
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    result["outputs"] = {
        "json": str(args.output_dir / "signal_kinematics.json"),
        "table_csv": str(args.output_dir / "kinematics_table.csv"),
        "plots": [],
    }
    if all_rows:
        result["outputs"]["plots"] = write_plots(all_rows, args.output_dir)
    result["outputs"]["summary_md"] = str(args.output_dir / "summary.md")

    with (args.output_dir / "kinematics_table.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(COLUMNS), extrasaction="ignore")
        writer.writeheader()
        for row in all_rows:
            writer.writerow({k: (f"{row[k]:.10g}" if isinstance(row[k], float) else row[k])
                             for k in COLUMNS if k in row})
    (args.output_dir / "signal_kinematics.json").write_text(
        json.dumps(result, indent=2, default=float) + "\n")
    (args.output_dir / "summary.md").write_text(_summary_markdown(result) + "\n")

    print(json.dumps({"samples": {
        label: {"processed_events": record["processed_events"],
                "complete_b_decays": record["complete_b_decays"],
                "chains_b_plus": record["chains_b_plus"],
                "chains_b_minus": record["chains_b_minus"],
                "other_b_decays": record["other_b_decays"],
                "unexpected_signal_like_daughters": record["unexpected_signal_like_daughters"]}
        for label, record in samples.items()},
        "combined_thresholds": {k: v["thresholds"][f"{SIGNAL_THRESHOLD:g}"]
                                for k, v in combined_channels.items()},
        "hard_checks": result["hard_checks"]}, indent=2, default=float))
    return 0 if not hard_failures else 1


def _git_revision():
    try:
        import subprocess
        head = subprocess.check_output(["git", "-C", str(Path(__file__).resolve().parents[2]),
                                        "rev-parse", "HEAD"], text=True).strip()
        dirty = subprocess.call(["git", "-C", str(Path(__file__).resolve().parents[2]),
                                 "diff", "--quiet", "HEAD"])
        return head + ("" if dirty == 0 else "+dirty")
    except Exception:  # noqa: BLE001
        return "unknown"


def _fmt(value, spec=".4f"):
    return "n/a" if value is None else format(value, spec)


def _summary_markdown(result) -> str:
    lines = [
        "# B+ -> l+ nu gamma three-body PHSP: Stage 0 generator audit",
        "",
        f"Created {result['created']} at revision `{result['repo_revision']}`.",
        "",
        "Scenario: forced aliased B+/B- -> l+/- nu gamma, three-body PHSP, QED final-state",
        "radiation only where the decay requests it (none on the signal line),",
        "established IDEA Delphes card, stock key4hep generation stack. The forced 1.0",
        "fraction is not a branching fraction and the PHSP photon spectrum is not the",
        "physical one.",
        "",
        "## Samples",
        "",
        "| sample | events | complete B | B+ | B- | other B decays |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for label, record in result["samples"].items():
        lines.append(f"| {label} | {record['processed_events']} | {record['complete_b_decays']} | "
                     f"{record['chains_b_plus']} | {record['chains_b_minus']} | "
                     f"{record['other_b_decays']} |")
    lines += ["", "## Kinematics", "",
              "| set | chains | <E_gamma*> [GeV] | PHSP <E_gamma*> | "
              f"E_gamma*>{SIGNAL_THRESHOLD:g} GeV | PHSP fraction | KS p (shape) |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    for name, summary in result["kinematics"]["combined"].items():
        threshold = summary["thresholds"][f"{SIGNAL_THRESHOLD:g}"]
        lines.append(
            f"| {name} | {summary['chains']} | {_fmt(summary['egamma_star_mean_gev'])} +/- "
            f"{_fmt(summary['egamma_star_mean_se_gev'])} | "
            f"{_fmt(summary['egamma_star_mean_phsp_expectation_gev'])} | "
            f"{threshold['n_above']}/{threshold['n']} = {_fmt(threshold['fraction'], '.3f')} +/- "
            f"{_fmt(threshold['fraction_se'], '.3f')} | {_fmt(threshold['phsp_expectation'], '.3f')} | "
            f"{_fmt(summary['egamma_star_ks_vs_phsp']['p'], '.3f')} |")
    lines += ["", "Lepton angle: `cos_theta_l` is the charged lepton direction in the l-nu rest",
              "frame against the l-nu flight direction in the B rest frame; PHSP is exactly flat",
              "in it (KS p per set above is for E_gamma*, the angle test is in the JSON).",
              "",
              f"Hard generator checks: {'PASS' if result['hard_checks']['ok'] else 'FAIL'}"
              + ("" if result["hard_checks"]["ok"] else ": " + "; ".join(result["hard_checks"]["failed"])),
              "",
              "Outputs: `signal_kinematics.json` (counters, conventions, closure residuals),",
              "`kinematics_table.csv` (one row per complete chain, full four-vectors),",
              "`egamma_star.png`, `cos_theta_l.png`."]
    return "\n".join(lines).rstrip()


if __name__ == "__main__":
    raise SystemExit(main())
