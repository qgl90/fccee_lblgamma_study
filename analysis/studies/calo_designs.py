"""Calorimeter-design emulation columns (calo_emulation.h), shared by the decay chains.

A reco config may carry a ``calo_designs`` list; each entry defines, per
candidate, ``<prefix>_mass_calo_<name>``, ``<prefix>_gamma_e_calo_<name>``,
``<prefix>_gamma_nmerged_calo_<name>`` and ``<prefix>_gamma_vetomass_calo_<name>``.
An empty list leaves the chain unchanged. The data frame must provide
``candidates``, ``ReconstructedParticles``, ``Particle``, ``AssocReco``,
``AssocMC``, ``MCParents`` and ``event_entry``.
"""
import zlib

MERGE_MODES = {"tower": 0, "distance": 1}
# Everything this candidate-level (frozen) emulation passes to C++. Any other key would be silently ignored.
KEYS = {"name", "note", "stochastic", "constant", "electronics", "angular", "angular_a", "angular_b", "angular_c",
        "merge_mode", "merge_size", "threshold_gev"}
FIELDS = (("mass", "mass_calo"), ("neutral_energy", "gamma_e_calo"),
          ("n_merged", "gamma_nmerged_calo"), ("veto_mass", "gamma_vetomass_calo"))


def load(config, repo_root=None):
    """``calo_designs`` may be a list or the path (repo-relative) of a JSON with a ``designs`` list."""
    from pathlib import Path
    import json
    value = config.get("calo_designs", [])
    if isinstance(value, str):
        root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[2]
        value = json.loads((root / value).read_text())["designs"]
    return validate(value)


def validate(designs):
    for d in designs:
        if not isinstance(d.get("name"), str) or not d["name"].replace("_", "").isalnum():
            raise ValueError(f"Invalid calo design name: {d}")
        if d.get("merge_mode", "tower") not in MERGE_MODES:
            raise ValueError(f"merge_mode must be tower or distance: {d}")
        if set(d) - KEYS:
            raise ValueError(f"{d['name']}: {sorted(set(d) - KEYS)} not supported by the candidate-level emulation; "
                             "use analysis/emulation")
    return designs


def attach(df, designs, wrapper, prefix):
    """wrapper: emulate_lb, emulate_mumu or emulate_gg; prefix: lb, bs or gg."""
    if not designs:
        return df
    if "MCDaughters" not in [str(c) for c in df.GetColumnNames()]:
        df = df.Alias("MCDaughters", "Particle#1.index")
    for d in designs:
        df = df.Define(
            f"calo_{d['name']}",
            f"FCCAnalyses::CaloEmulation::{wrapper}(candidates, "
            "ReconstructedParticles.size(), Particle, AssocReco, AssocMC, MCParents, "
            f"MCDaughters, event_entry, {float(d.get('stochastic', 0.03))!r}, "
            f"{float(d.get('constant', 0.005))!r}, {float(d.get('electronics', 0.002))!r}, "
            f"{float(d.get('angular', -1.))!r}, {MERGE_MODES[d.get('merge_mode', 'tower')]}, "
            f"{float(d.get('merge_size', 0.02))!r}, {float(d.get('threshold_gev', 2.0))!r}, "
            f"{zlib.crc32(d['name'].encode())}ULL"
            + (f", {float(d['angular_a'])!r}, {float(d.get('angular_b', 0.))!r}, {float(d.get('angular_c', 0.))!r}"
               if "angular_a" in d else "") + ")")
        for field, branch in FIELDS:
            df = df.Define(f"{prefix}_{branch}_{d['name']}", f"calo_{d['name']}.{field}")
    return df


def branches(designs, prefix):
    return [f"{prefix}_{branch}_{d['name']}" for d in designs for _, branch in FIELDS]
