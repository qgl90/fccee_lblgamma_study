"""Whole-event calorimeter emulation for any EDM4hep sample: design tables and RDataFrame columns.

    from emulation import calo_container as calo        # with analysis/ on sys.path
    design = calo.load("config/calo_designs_v4.json", "idea_crystal")
    df, view = calo.attach(df, design)
    # build candidates from view.particles, view.photons, view.assoc_reco, view.assoc_mc

``calo.NOMINAL`` is the view of the untouched Delphes event. A decay chain written against a view therefore runs
unchanged on the input detector or on any emulated design. Physics and algorithm: calo_container.h, calo_response.h.
"""
from collections import namedtuple
import json
import math
from pathlib import Path
import zlib

REPO = Path(__file__).resolve().parents[2]
INCLUDE_DIR = Path(__file__).resolve().parent
HEADERS = ("calo_response.h", "calo_container.h")

View = namedtuple("View", "design particles photons electrons assoc_reco assoc_mc muons")
NOMINAL = View(None, "ReconstructedParticles", "SelectedPhotonIndices", "ElectronIndices", "AssocReco", "AssocMC",
               "SelectedMuonIndices")


def _choice(**codes):
    return lambda v: codes[v]


def _number(low=-math.inf, high=math.inf, strict=False):
    def check(v):
        v = float(v)
        if not (low < v if strict else low <= v) or v > high or math.isnan(v):
            raise ValueError(f"{v} outside allowed range")
        return v
    return check


def _model(v):
    if v not in (0, 1, 2):
        raise ValueError(f"{v} is not 0, 1 or 2")
    return int(v)


# JSON key, default, conversion. The order is the member order of CaloResponse::Design.
FIELDS = (
    ("stochastic", 0.03, _number(0.)),
    ("constant", 0.005, _number(0.)),
    ("electronics", 0.002, _number(0.)),
    ("angular", -1.0, _number()),
    ("angular_a", -1.0, _number()),
    ("angular_b", 0.0, _number(0.)),
    ("angular_c", 0.0, _number(0.)),
    ("angular_model", 0, _model),
    ("direction_reference", "flight", _choice(flight=0, impact=1)),
    ("merge_mode", "tower", _choice(tower=0, distance=1)),
    ("merge_size", 0.02, _number(0., strict=True)),
    ("threshold_gev", 2.0, _number(0.)),
    ("energy_max_gev", 1e300, _number(0., strict=True)),
    ("ecal_min_significance", 0.0, _number(0.)),
    ("efficiency", 1.0, _number(0., 1.)),
    ("eta_max", 3.0, _number(0., strict=True)),
    ("geometry_r_mm", 2250.0, _number(0., strict=True)),
    ("geometry_z_mm", 2500.0, _number(0., strict=True)),
    ("pointing_model", 0, _model),
    ("truth_pool", "all", _choice(linked=0, all=1)),
    ("seed", "content", _choice(event_entry=0, content=1)),
)
_KNOWN = {key for key, _, _ in FIELDS} | {"name", "note"}


def resolve(design):
    """Numeric C++ values of one design; any unknown key or invalid value is an error, never ignored."""
    name = design.get("name")
    if not isinstance(name, str) or not name.replace("_", "").isalnum():
        raise ValueError(f"invalid design name: {name!r}")
    unknown = set(design) - _KNOWN
    if unknown:
        raise ValueError(f"{name}: unknown design keys {sorted(unknown)}")
    values = []
    for key, default, convert in FIELDS:
        try:
            values.append(convert(design.get(key, default)))
        except (KeyError, TypeError, ValueError) as err:
            raise ValueError(f"{name}: bad value {design.get(key)!r} for {key}") from err
    return values


def load_table(table):
    """All designs of a table, by name. A ``defaults`` block applies to every row that does not set the key."""
    path = Path(table)
    content = json.loads((path if path.is_absolute() else REPO / path).read_text())
    designs = {}
    for row in content["designs"]:
        design = {**content.get("defaults", {}), **row}
        resolve(design)
        if design["name"] in designs:
            raise ValueError(f"{table}: duplicate design {design['name']}")
        designs[design["name"]] = design
    return designs


def load(table, name):
    designs = load_table(table)
    if name not in designs:
        raise ValueError(f"{table}: no design {name!r}; known: {sorted(designs)}")
    return designs[name]


def cpp_design(design):
    values = ", ".join(repr(v) for v in resolve(design))
    return f"FCCAnalyses::CaloResponse::Design{{{values}, {zlib.crc32(design['name'].encode())}ULL}}"


_ALIASES = {
    "AssocReco": "MCRecoAssociations#0.index",
    "AssocMC": "MCRecoAssociations#1.index",
    "MCParents": "Particle#0.index",
    "MCDaughters": "Particle#1.index",
    "SelectedPhotonIndices": "Photon#0.index",
    "ElectronIndices": "Electron#0.index",
    "SelectedMuonIndices": "Muon#0.index",
}


def ensure_inputs(df):
    """Define the EDM4hep aliases used by the views, where the caller has not."""
    have = {str(c) for c in df.GetColumnNames()}
    for alias, raw in _ALIASES.items():
        if alias in have:
            continue
        if raw in have:
            df = df.Alias(alias, raw)
        elif alias in ("ElectronIndices", "SelectedMuonIndices"):
            df = df.Define(alias, "ROOT::VecOps::RVec<int>()")
        else:
            raise KeyError(f"input has no {raw!r}")
    if "event_entry" not in have:
        df = df.Define("event_entry", "static_cast<unsigned long long>(rdfentry_)")
    return df


_VIEW_FIELDS = {"particles": "particles", "photons": "selected_photons", "electrons": "electrons",
                "assoc_reco": "assoc_reco", "assoc_mc": "assoc_mc"}
COUNTERS = ("n_reco_photons", "n_unmatched_reco_photons", "n_input_selected", "n_mc_photons", "n_clusters",
            "n_merged", "n_selected", "n_electrons", "n_electrons_dropped")
POINTING = ("pointing_theta", "pointing_phi", "pointing_sigma_theta", "pointing_sigma_phi",
            "pointing_hit_x", "pointing_hit_y", "pointing_hit_z", "pointing_valid")


def event_expression(design):
    """C++ expression of the rebuilt event (CaloContainer::Event). Needs the columns of ``ensure_inputs``."""
    return ("FCCAnalyses::CaloContainer::rebuild(ReconstructedParticles, Particle, AssocReco, AssocMC, "
            f"SelectedPhotonIndices, ElectronIndices, MCParents, MCDaughters, event_entry, {cpp_design(design)})")


def attach(df, design, prefix="calo"):
    """Rebuild the event with ``design`` (None = input detector). Returns the frame and its View."""
    df = ensure_inputs(df)
    if design is None:
        return df, NOMINAL
    name = design["name"]
    event = f"{prefix}_event_{name}"
    df = df.Define(event, event_expression(design))
    for column, field in _VIEW_FIELDS.items():
        df = df.Define(f"{prefix}_{column}_{name}", f"{event}.{field}")
    for field in COUNTERS + POINTING:
        df = df.Define(f"{prefix}_{field}_{name}", f"{event}.{field}")
    muons = f"{prefix}_muons_{name}"
    df = df.Define(muons, f"FCCAnalyses::CaloContainer::remap(SelectedMuonIndices, {event}.new_index)")
    return df, View(name, *(f"{prefix}_{column}_{name}" for column in _VIEW_FIELDS), muons)


def counter_branches(design, prefix="calo"):
    return [] if design is None else [f"{prefix}_{c}_{design['name']}" for c in COUNTERS]
