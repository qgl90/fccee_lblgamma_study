"""Truth-based full ECAL-container emulation (calo_container_emulation.h).

Use this instead of ``calo_designs.attach`` when the next analysis steps need
the rebuilt ``ReconstructedParticles`` collection and its ``MCRecoAssociations``
rather than a per-candidate smeared mass.  One input event can produce one
duplicate collection per design; the input collections are untouched.

Call ``attach`` in the Define chain after the event entry and the raw
EDM4hep associations are available (or let it create the usual aliases):

    import calo_container_emulation as cce
    df = cce.attach(df, designs, prefix="calo", eta_max=3.0)

Then downstream modules use ``cce.columns(name)``, e.g.::

    c = cce.columns("idea_crystal")
    # c["particles"], c["selected_photons"], c["assoc_reco"], c["assoc_mc"]

``b2gammagamma_reco.build_dataframe(..., container_design=name)`` is wired to
these columns as the reference downstream integration.
"""
import zlib

MERGE_MODES = {"tower": 0, "distance": 1}
TRUTH_POOLS = {"linked": 0, "all": 1}

_POINTING = (
    "pointing_theta",
    "pointing_phi",
    "pointing_sigma_theta",
    "pointing_sigma_phi",
    "pointing_hit_x",
    "pointing_hit_y",
    "pointing_hit_z",
    "pointing_valid",
)

_DIAGNOSTICS = (
    "n_reco_photons",
    "n_unmatched_reco_photons",
    "n_mc_photons",
    "n_clusters",
    "n_selected",
    "n_merged",
    "n_input_selected",
    "n_electrons",
    "n_electrons_dropped",
)


def _validate(designs):
    for d in designs:
        name = d.get("name")
        if not isinstance(name, str) or not name.replace("_", "").isalnum():
            raise ValueError(f"Invalid calo design name: {d}")
        if d.get("merge_mode", "tower") not in MERGE_MODES:
            raise ValueError(f"merge_mode must be tower or distance: {d}")
        merge_size = float(d.get("merge_size", 0.02))
        if merge_size <= 0:
            raise ValueError(f"merge_size must be positive: {d}")
        for key in ("stochastic", "constant", "electronics", "angular", "threshold_gev",
                    "energy_max_gev", "ecal_min_significance", "efficiency",
                    "geometry_r_mm", "geometry_z_mm"):
            if key in d:
                float(d[key])
        if "eta_max" in d and float(d["eta_max"]) <= 0:
            raise ValueError(f"eta_max must be positive: {d}")
        if "energy_max_gev" in d and float(d["energy_max_gev"]) <= 0:
            raise ValueError(f"energy_max_gev must be positive: {d}")
        if "ecal_min_significance" in d and float(d["ecal_min_significance"]) < 0:
            raise ValueError(f"ecal_min_significance must be non-negative: {d}")
        if "efficiency" in d and not (0.0 <= float(d["efficiency"]) <= 1.0):
            raise ValueError(f"efficiency must be in [0,1]: {d}")
        if "angular_model" in d and int(d["angular_model"]) not in (0, 1, 2):
            raise ValueError(f"angular_model must be 0, 1 or 2: {d}")
        if "pointing_model" in d and int(d["pointing_model"]) not in (0, 1, 2):
            raise ValueError(f"pointing_model must be 0, 1 or 2: {d}")
        if str(d.get("truth_pool", "all")) not in TRUTH_POOLS:
            raise ValueError(f"truth_pool must be 'all' or 'linked': {d}")
        for key in ("angular_a", "angular_b", "angular_c"):
            if key in d:
                float(d[key])
        for key in ("geometry_r_mm", "geometry_z_mm"):
            if key in d and float(d[key]) <= 0:
                raise ValueError(f"{key} must be positive: {d}")
    return designs


validate = _validate


def ensure_aliases(df):
    """Create the standard aliases if the caller has not already made them."""
    cols = [str(c) for c in df.GetColumnNames()]
    required = {
        "AssocReco": "MCRecoAssociations#0.index",
        "AssocMC": "MCRecoAssociations#1.index",
        "MCParents": "Particle#0.index",
        "MCDaughters": "Particle#1.index",
        "SelectedPhotonIndices": "Photon#0.index",
        "ElectronIndices": "Electron#0.index",
    }
    for alias, raw in required.items():
        if alias not in cols:
            if raw not in cols:
                if alias == "ElectronIndices":
                    df = df.Define(alias, "ROOT::VecOps::RVec<int>()")
                    continue
                raise KeyError(f"Missing EDM4hep column {raw!r} for alias {alias!r}")
            df = df.Alias(alias, raw)
    if "event_entry" not in cols:
        df = df.Define("event_entry", "static_cast<unsigned long long>(rdfentry_)")
    return df


def columns(design_name, prefix="calo"):
    """Column names produced for one design by ``attach``."""
    base = f"{prefix}_{design_name}"
    out = {
        "container": f"{prefix}_container_{design_name}",
        "particles": f"{prefix}_particles_{design_name}",
        "selected_photons": f"{prefix}_photons_{design_name}",
        "electrons": f"{prefix}_electrons_{design_name}",
        "assoc_reco": f"{prefix}_assoc_reco_{design_name}",
        "assoc_mc": f"{prefix}_assoc_mc_{design_name}",
        # Explicit scenario-suffixed names: use these downstream so the code
        # shows which collection was rebuilt.
        "scenario_particles": f"ReconstructedParticles_{design_name}",
        "scenario_selected_photons": f"SelectedPhotons_{design_name}",
        "scenario_electrons": f"Electrons_{design_name}",
        "scenario_assoc_reco": f"AssocReco_{design_name}",
        "scenario_assoc_mc": f"AssocMC_{design_name}",
    }
    for field in _POINTING:
        out[field] = f"{prefix}_{field}_{design_name}"
        out["scenario_" + field] = f"{field.capitalize()}_{design_name}"
    for diag in _DIAGNOSTICS:
        out[diag] = f"{prefix}_{diag}_{design_name}"
    return out


def branches(designs, prefix="calo"):
    out = []
    for d in designs:
        c = columns(d["name"], prefix)
        out.extend([c["particles"], c["selected_photons"], c["electrons"],
                    c["assoc_reco"], c["assoc_mc"]] +
                   [c[k] for k in _POINTING] + [c[k] for k in _DIAGNOSTICS])
    return out


def expression(design, eta_max=3.0):
    d = design
    name = d["name"]
    mode = MERGE_MODES[d.get("merge_mode", "tower")]
    ang_a = float(d.get("angular_a", -1.0))
    ang_b = float(d.get("angular_b", 0.0))
    ang_c = float(d.get("angular_c", 0.0))
    acceptance = float(d.get("eta_max", eta_max))
    energy_max = float(d.get("energy_max_gev", 1e300))
    if not (energy_max > 0.0):
        energy_max = 1e300
    min_sig = float(d.get("ecal_min_significance", 0.0))
    efficiency = float(d.get("efficiency", 1.0))
    angular_model = int(d.get("angular_model", 0))
    pointing_model = int(d.get("pointing_model", 0))
    truth_pool = TRUTH_POOLS[str(d.get("truth_pool", "all"))]
    geometry_r = float(d.get("geometry_r_mm", 2250.0))
    geometry_z = float(d.get("geometry_z_mm", 2500.0))
    return (
        "FCCAnalyses::CaloContainerEmulation::rebuild("
        "ReconstructedParticles, Particle, AssocReco, AssocMC, "
        "SelectedPhotonIndices, ElectronIndices, MCParents, MCDaughters, event_entry, "
        f"{float(d.get('stochastic', 0.03))!r}, "
        f"{float(d.get('constant', 0.005))!r}, "
        f"{float(d.get('electronics', 0.002))!r}, "
        f"{float(d.get('angular', -1.0))!r}, {mode}, "
        f"{float(d.get('merge_size', 0.02))!r}, "
        f"{float(d.get('threshold_gev', 2.0))!r}, "
        f"{zlib.crc32(name.encode())}ULL, "
        f"{ang_a!r}, {ang_b!r}, {ang_c!r}, {acceptance!r}, "
        f"{energy_max!r}, {min_sig!r}, {efficiency!r}, "
        f"{angular_model}, {geometry_r!r}, {geometry_z!r}, {pointing_model}, {truth_pool})"
    )


def attach(df, designs, prefix="calo", eta_max=3.0):
    """Define one rebuilt ECAL event container per design.

    Parameters
    ----------
    df : ROOT.RDataFrame
        Frame with ``ReconstructedParticles``, ``Particle`` and the usual
        EDM4hep association columns (aliases are created if absent).
    designs : list of dict
        Rows of ``config/calo_designs_v3.json`` (or compatible dicts).
    prefix : str
        Prefix for every output column.
    eta_max : float
        MC photon acceptance used when pooling truth photons.

    Returns
    -------
    ROOT.RDataFrame
        The same frame with, per design, the rebuilt ``particles``,
        ``selected_photons``, association arrays and diagnostic counters.
    """
    designs = _validate(designs)
    if not designs:
        return df
    df = ensure_aliases(df)
    for d in designs:
        name = d["name"]
        c = columns(name, prefix)
        df = df.Define(c["container"], expression(d, eta_max=eta_max))
        for field, key in (
            ("particles", "particles"),
            ("selected_photons", "selected_photons"),
            ("electrons", "electrons"),
            ("assoc_reco", "assoc_reco"),
            ("assoc_mc", "assoc_mc"),
        ):
            df = df.Define(c[key], f"{c['container']}.{field}")
        for field in _POINTING:
            df = df.Define(c[field], f"{c['container']}.{field}")
        for diag in _DIAGNOSTICS:
            df = df.Define(c[diag], f"{c['container']}.{diag}")
        for source, alias_key in (
            ("particles", "scenario_particles"),
            ("selected_photons", "scenario_selected_photons"),
            ("electrons", "scenario_electrons"),
            ("assoc_reco", "scenario_assoc_reco"),
            ("assoc_mc", "scenario_assoc_mc"),
        ):
            df = df.Alias(c[alias_key], c[source])
        for field in _POINTING:
            df = df.Alias(c["scenario_" + field], c[field])
    return df
