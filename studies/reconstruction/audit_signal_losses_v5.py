#!/usr/bin/env python3
"""v5 split of generated signal losses into reconstructed daughters and selections.

Runs audit_signal_losses.py unchanged except for the stage list, which follows
analysis/studies/lb2lambda_gamma_cutflow_v5.py (3D flight requirements,
fitted-Lambda candidate window, final E(Lambda_b) stage). Same arguments:
--mc EDM4hep input, --cutflow v5 cutflow ROOT output, --output-dir.
"""
import audit_signal_losses as audit

audit.STAGES = [
    ("generated", "Generated pπγ chain"),
    ("proton_track", "Proton or antiproton track"),
    ("both_tracks", "Both charged tracks"),
    ("three_objects", "Both tracks and photon"),
    ("selected_photon", "IDEA selected photon"),
    ("valid_pv", "Valid reconstructed PV"),
    ("nonprimary_tracks", "Both tracks outside PV set"),
    ("daughter_d0", "Both daughter d0 ≥ 3σ"),
    ("vertex_fit_valid", "Valid Λ0 vertex fit"),
    ("vertex_chi2", "SV χ² ≤ 9"),
    ("flight_distance", "PV→SV L_xyz ≥ 0.3 mm"),
    ("flight_significance", "PV→SV L_xyz/σ ≥ 2"),
    ("lambda_mass_window", "Fitted Λ0 mass 0.7–1.3 GeV"),
    ("closest_mass_hypothesis", "Closest fitted mass hypothesis"),
    ("candidate_lambda_window", "Fitted |m(pπ)−mΛ| ≤ 12.5 MeV"),
    ("lb_mass_window", "4.5 ≤ m(pπγ) ≤ 6.5 GeV"),
    ("same_hemisphere", "Photon in Λ0 thrust hemisphere"),
    ("lb_energy", "E(Λb) ≥ 10.5 GeV"),
]
audit.PLOT_STAGES = [stage for stage in audit.STAGES if stage[0] in {
    "generated", "both_tracks", "three_objects", "selected_photon", "valid_pv",
    "nonprimary_tracks", "daughter_d0", "vertex_chi2", "flight_distance",
    "flight_significance", "candidate_lambda_window", "lb_mass_window",
    "same_hemisphere", "lb_energy"}]

if __name__ == "__main__":
    audit.main()
