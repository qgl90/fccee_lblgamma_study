// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Event-shape variables of a B -> (h+ h-) gamma candidate, for the preselection and the BDT: angles to the thrust axis,
// energy of the rest of the candidate's hemisphere and of the opposite one, energy in cones around the B direction,
// other displaced tracks, and the h+ helicity angle. Candidate daughters never enter the sums. Blind of truth.
//
// may_have_candidate() is a cheap event filter on measured momenta, run before the primary-vertex fit and the thrust
// (the slow steps). Its margins cover the momentum change of the vertex fit; the builder applies the exact cuts.
#ifndef RADIATIVE_B_EVENT_TOPOLOGY_H
#define RADIATIVE_B_EVENT_TOPOLOGY_H

#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "TLorentzVector.h"
#include "edm4hep/ReconstructedParticleData.h"

namespace FCCAnalyses::EventTopology {

using ROOT::VecOps::RVec;
using Particles = RVec<edm4hep::ReconstructedParticleData>;

inline TLorentzVector p4(const edm4hep::ReconstructedParticleData& p, double m) {
  TLorentzVector v; v.SetXYZM(p.momentum.x, p.momentum.y, p.momentum.z, m); return v;
}

inline bool may_have_candidate(const Particles& particles, const RVec<int>& photons, double m1, double m2, double mres,
                               double half_window, double mb_min, double mb_max, double e_min) {
  const double dm = 0.010, db = 0.10, de = 0.30;  // margins (GeV)
  std::vector<int> plus, minus;
  for (size_t i = 0; i < particles.size(); ++i) {
    if (particles[i].charge > 0) plus.push_back(i);
    if (particles[i].charge < 0) minus.push_back(i);
  }
  for (int i : plus) for (int j : minus) {
    const TLorentzVector r = p4(particles[i], m1) + p4(particles[j], m2);
    if (std::abs(r.M() - mres) > half_window + dm) continue;
    for (int g : photons) {
      if (g < 0 || static_cast<size_t>(g) >= particles.size()) continue;
      const TLorentzVector b = r + p4(particles[g], 0.);
      if (b.E() > e_min - de && b.M() > mb_min - db && b.M() < mb_max + db) return true;
    }
  }
  return false;
}

struct Result {
  RVec<float> cos_thrust_b, cos_thrust_hh, cos_thrust_gamma, angle_hh_gamma, cos_helicity;
  RVec<float> e_same_rest, e_same_rest_charged, e_opp, e_opp_charged, b_energy_fraction;
  RVec<float> e_cone03, e_cone05, e_cone10;
  RVec<int> n_cone03, n_cone05, n_cone10, n_displaced_same, n_displaced_opp;
};

// Per candidate: reco indices of h+, h- and the photon; m_h the mass given to both tracks.
// primary_mask: per track of the EFlowTrack collection, true if used in the primary vertex.
inline Result compute(const Particles& particles, const RVec<bool>& primary_mask, const RVec<float>& thrust,
                      const std::vector<int>& h1, const std::vector<int>& h2, const std::vector<int>& g, double m_h) {
  Result out;
  TVector3 axis(0., 0., 1.);
  if (thrust.size() >= 4) axis.SetXYZ(thrust[1], thrust[2], thrust[3]);
  axis = axis.Unit();
  for (size_t i = 0; i < h1.size(); ++i) {
    const TLorentzVector a = p4(particles[h1[i]], m_h), b = p4(particles[h2[i]], m_h), ph = p4(particles[g[i]], 0.);
    const TLorentzVector hh = a + b, cand = hh + ph;
    const auto cos_axis = [&](const TLorentzVector& v) { return static_cast<float>(std::abs(v.Vect().Unit().Dot(axis))); };
    out.cos_thrust_b.push_back(cos_axis(cand)); out.cos_thrust_hh.push_back(cos_axis(hh));
    out.cos_thrust_gamma.push_back(cos_axis(ph));
    out.angle_hh_gamma.push_back(hh.Angle(ph.Vect()));
    // angle of h+ in the hh rest frame against the hh flight direction in the B rest frame
    TLorentzVector a_rest = a, b_in_hh = cand;
    a_rest.Boost(-hh.BoostVector()); b_in_hh.Boost(-hh.BoostVector());
    out.cos_helicity.push_back(static_cast<float>(std::cos(a_rest.Angle(-b_in_hh.Vect()))));
    const double side = cand.Vect().Dot(axis);
    double es = 0., esc = 0., eo = 0., eoc = 0., ec[3] = {0., 0., 0.};
    int nc[3] = {0, 0, 0}, ds = 0, dopp = 0;
    const double cone[3] = {0.3, 0.5, 1.0};  // radians, angle to the B direction
    for (size_t j = 0; j < particles.size(); ++j) {
      if (static_cast<int>(j) == h1[i] || static_cast<int>(j) == h2[i] || static_cast<int>(j) == g[i]) continue;
      const auto& q = particles[j];
      const TVector3 v(q.momentum.x, q.momentum.y, q.momentum.z);
      if (!std::isfinite(v.Mag2()) || !std::isfinite(q.energy) || v.Mag2() <= 0.) continue;
      const bool same = side * v.Dot(axis) >= 0.;
      const bool charged = q.charge != 0.f;
      const bool displaced = charged && q.tracks_begin < q.tracks_end && q.tracks_begin < primary_mask.size() &&
                             !primary_mask[q.tracks_begin];
      (same ? es : eo) += q.energy;
      if (charged) (same ? esc : eoc) += q.energy;
      if (displaced) ++(same ? ds : dopp);
      const double angle = cand.Vect().Angle(v);
      for (int k = 0; k < 3; ++k) if (angle < cone[k]) { ec[k] += q.energy; ++nc[k]; }
    }
    out.e_same_rest.push_back(es); out.e_same_rest_charged.push_back(esc);
    out.e_opp.push_back(eo); out.e_opp_charged.push_back(eoc);
    out.b_energy_fraction.push_back(cand.E() / (cand.E() + es));
    out.e_cone03.push_back(ec[0]); out.e_cone05.push_back(ec[1]); out.e_cone10.push_back(ec[2]);
    out.n_cone03.push_back(nc[0]); out.n_cone05.push_back(nc[1]); out.n_cone10.push_back(nc[2]);
    out.n_displaced_same.push_back(ds); out.n_displaced_opp.push_back(dopp);
  }
  return out;
}

}  // namespace FCCAnalyses::EventTopology

#endif
