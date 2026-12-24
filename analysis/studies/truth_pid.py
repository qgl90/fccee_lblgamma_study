"""Perfect-charged-PID flag (truth_pid.h), shared by the decay chains.

Enabled by ``"charged_pid_flag": true`` in a reco config. Defines, per candidate,
``<prefix>_pid_ok`` = 1 when the candidate's two charged tracks carry the assigned
species (unique reco->MC link). Nothing is selected in Stage 1: the perfect-PID
scenario is ``<prefix>_pid_ok == 1`` offline. For Lambda_b the builder must keep
both p/pi assignments (``choose_closest_mass_hypothesis: false``), otherwise the
correct one can be dropped before the flag is evaluated.
"""
SPECS = {  # prefix: (first index column, second index column, |PDG| first, |PDG| second)
    "lb": ("lb_proton_index", "lb_pion_index", 2212, 211),
    "bk": ("bk_kaon_index", "bk_pion_index", 321, 211),
    "bp": ("bk_kaon_index", "bk_pion_index", 321, 321),  # phi -> K+ K- from the K pi builder: K+, K-
    "bs": ("bs_muplus_index", "bs_muminus_index", 13, 13),
}


def enabled(config):
    return bool(config.get("charged_pid_flag", False))


def check(config, prefix):
    if enabled(config) and prefix == "lb" and config.get("choose_closest_mass_hypothesis", False):
        raise ValueError("charged_pid_flag needs choose_closest_mass_hypothesis: false "
                         "(keep both p/pi assignments so the correct one survives)")


def attach(df, config, prefix, view=None):
    if not enabled(config):
        return df
    check(config, prefix)
    first, second, a, b = SPECS[prefix]
    particles, assoc_reco, assoc_mc = ((view.particles, view.assoc_reco, view.assoc_mc) if view else
                                       ("ReconstructedParticles", "AssocReco", "AssocMC"))
    cols = [str(c) for c in df.GetColumnNames()]
    if "reco_true_abs_pdg" not in cols:
        df = df.Define("reco_true_abs_pdg", "FCCAnalyses::TruthPID::reco_true_abs_pdg("
                       f"{particles}.size(), {assoc_reco}, {assoc_mc}, Particle)")
    return df.Define(f"{prefix}_pid_ok", f"FCCAnalyses::TruthPID::pair_ok(candidates.{first}, "
                     f"candidates.{second}, reco_true_abs_pdg, {a}, {b})")


def branches(config, prefix):
    return [f"{prefix}_pid_ok"] if enabled(config) else []


def include(config):
    return ["truth_pid.h"] if enabled(config) else []
