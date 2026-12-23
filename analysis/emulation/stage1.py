"""Detector scenario of one Stage 1 job, shared by every decay chain.

    SCENARIO = stage1.scenario(CONFIG)                  # None = the input Delphes detector, chain unchanged
    df, view = stage1.attach(df, SCENARIO)              # before anything reads photons or particles
    ... build candidates, isolation and truth labels from `view` ...
    branches += stage1.branches(SCENARIO)

Config keys (environment variable wins, so one config serves every design):
  calo_design            CALO_DESIGN             design name; absent or "delphes" = input detector
  calo_design_table      CALO_DESIGN_TABLE       design table, default config/calo_designs_v4.json
  photon_threshold_gev   CALO_PHOTON_THRESHOLD   threshold of the selected (signal) photons, instead of the table's.
                         Store with the lowest value and cut on the photon energy offline: the emulated photon does
                         not depend on the threshold.
  soft_photon_min_gev    CALO_SOFT_PHOTON_MIN    store all photons above this energy (calo_photon_*) for pi0/eta vetoes
  flavour_tag_input      CALO_FLAVOUR_TAG_INPUT  "emulated" (default with a calo_design, PI decision 2026-12-23) or
                         "delphes" (tagging reads the original event; the only choice without a calo_design)
"""
import os
from collections import namedtuple
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from emulation import calo_container as calo  # noqa: E402

DEFAULT_TABLE = "config/calo_designs_v4.json"
Scenario = namedtuple("Scenario", "design table soft_photon_min tag_emulated")
_PHOTONS = ("calo_photon_index", "calo_photon_energy", "calo_photon_theta", "calo_photon_phi")


def _setting(config, key, variable):
    value = os.environ.get(variable, "")
    return value if value else config.get(key)


def default_tag_input(design):
    return "delphes" if design in (None, "", "delphes") else "emulated"


def scenario(config):
    name = _setting(config, "calo_design", "CALO_DESIGN")
    table = _setting(config, "calo_design_table", "CALO_DESIGN_TABLE") or DEFAULT_TABLE
    threshold = _setting(config, "photon_threshold_gev", "CALO_PHOTON_THRESHOLD")
    soft = _setting(config, "soft_photon_min_gev", "CALO_SOFT_PHOTON_MIN")
    tag = _setting(config, "flavour_tag_input", "CALO_FLAVOUR_TAG_INPUT") or default_tag_input(name)
    if tag not in ("delphes", "emulated"):
        raise ValueError(f"flavour_tag_input must be delphes or emulated, not {tag!r}")
    if name in (None, "delphes"):
        if tag == "emulated":
            raise ValueError("flavour_tag_input: emulated needs a calo_design")
        # A threshold in the config is meant for the emulated designs; asking for it by hand here is an error.
        if os.environ.get("CALO_PHOTON_THRESHOLD"):
            raise ValueError("the Delphes photon threshold is fixed in the card; CALO_PHOTON_THRESHOLD needs a calo_design")
        design = None
    else:
        for old in ("calo_designs", "container_design", "smearing_scenarios"):
            if config.get(old):
                raise ValueError(f"calo_design (whole event) and {old} (older emulation) cannot be combined")
        design = dict(calo.load(table, name))
        if threshold is not None:
            design["threshold_gev"] = float(threshold)
            calo.resolve(design)
    return Scenario(design, str(table) if design else None, None if soft is None else float(soft), tag == "emulated")


def includes(s):
    """Headers, relative to analysis/studies (FCCAnalyses prefixes the directory of the analysis module)."""
    return [f"../emulation/{h}" for h in calo.HEADERS] if s.design or s.soft_photon_min is not None else []


def attach(df, s):
    df, view = calo.attach(df, s.design)
    if s.design:
        for c in calo.COUNTERS:
            df = df.Define(f"calo_{c}", f"calo_{c}_{s.design['name']}")
        df = df.Define("calo_photon_threshold", repr(float(s.design["threshold_gev"])))
    if s.soft_photon_min is not None:
        df = (df.Define("calo_photon_index", f"FCCAnalyses::CaloContainer::photons_above({view.particles}, "
                        f"{s.soft_photon_min!r})")
                .Define("calo_photon_energy", f"FCCAnalyses::CaloContainer::photon_energy({view.particles}, calo_photon_index)")
                .Define("calo_photon_theta", f"FCCAnalyses::CaloContainer::photon_theta({view.particles}, calo_photon_index)")
                .Define("calo_photon_phi", f"FCCAnalyses::CaloContainer::photon_phi({view.particles}, calo_photon_index)"))
    return df, view


def branches(s):
    out = [f"calo_{c}" for c in calo.COUNTERS] + ["calo_photon_threshold"] if s.design else []
    return out + (list(_PHOTONS) if s.soft_photon_min is not None else [])


def tag_particles(s, view):
    """Particle collection read by the flavour tagger."""
    return view.particles if s.tag_emulated else calo.NOMINAL.particles
