// Author: Renato Quagliani (rquaglia@cern.ch)
// Truth-blind rectangular preselection mask for B0/Bs -> gamma gamma Stage1.
// Every candidate gets an aligned flag; the event is retained if any candidate
// passes. Unselected candidates remain in the tuple for diagnostics and can be
// removed downstream with gg_presel_pass.
#ifndef B2GAMGAM_STUDIES_B2GAMGAM_PRESELECTION_H
#define B2GAMGAM_STUDIES_B2GAMGAM_PRESELECTION_H

#include <cmath>
#include "ROOT/RVec.hxx"

namespace FCCAnalyses::B2GammaGammaPreselection {

using ROOT::VecOps::RVec;

inline bool finite_ok(float x) { return std::isfinite(x); }

inline RVec<int> mask(
    const RVec<float>& mass,
    const RVec<float>& photon1_energy,
    const RVec<float>& photon2_energy,
    const RVec<float>& opening_angle,
    const RVec<float>& delta_e,
    const RVec<float>& iso_g1_all_e,
    const RVec<float>& iso_g2_all_e,
    const RVec<float>& ft_B_other,
    double mass_min,
    double mass_max,
    double photon1_energy_min,
    double photon2_energy_min,
    double opening_angle_max,
    double delta_e_min,
    double iso_g1_all_e_max,
    double iso_g2_all_e_max,
    double ft_B_other_min) {
  const size_t n = mass.size();
  RVec<int> out(n, 0);
  if (photon1_energy.size() != n || photon2_energy.size() != n ||
      opening_angle.size() != n || delta_e.size() != n ||
      iso_g1_all_e.size() != n || iso_g2_all_e.size() != n ||
      ft_B_other.size() != n) {
    return out;
  }
  for (size_t i = 0; i < n; ++i) {
    const float m = mass[i], e1 = photon1_energy[i], e2 = photon2_energy[i];
    const float ang = opening_angle[i], de = delta_e[i];
    const float iso1 = iso_g1_all_e[i], iso2 = iso_g2_all_e[i];
    const float ft = ft_B_other[i];
    if (!finite_ok(m) || !finite_ok(e1) || !finite_ok(e2) ||
        !finite_ok(ang) || !finite_ok(de) || !finite_ok(iso1) ||
        !finite_ok(iso2) || !finite_ok(ft)) {
      continue;
    }
    const bool ok = (m >= mass_min && m <= mass_max &&
                     e1 >= photon1_energy_min &&
                     e2 >= photon2_energy_min &&
                     ang <= opening_angle_max &&
                     de >= delta_e_min &&
                     iso1 <= iso_g1_all_e_max &&
                     iso2 <= iso_g2_all_e_max &&
                     ft >= ft_B_other_min);
    out[i] = ok ? 1 : 0;
  }
  return out;
}

inline bool any(const RVec<int>& flags) {
  for (int x : flags) {
    if (x != 0) return true;
  }
  return false;
}

}  // namespace FCCAnalyses::B2GammaGammaPreselection

#endif
