// Author: Renato Quagliani (rquaglia@cern.ch)
//
// Photon-pointing observables for B(s) -> gamma gamma.
//
// Delphes PR #226 DualReadoutCalorimeter stores the vertex-agnostic pointing
// direction (ThetaP, PhiP) and its resolutions (ErrorThetaP, ErrorPhiP) in
// Candidate::DecayPosition / PositionError; TreeWriter writes them to Tower
// fields and k4SimDelphes (official pointing conversion) maps them to an
// EDM4hep Cluster:
//   iTheta = ThetaP, phi = PhiP,
//   directionError = {ErrorPhiP^2, 0, ErrorThetaP^2}.
// The truth-based container emulator exposes the same quantities as parallel
// per-particle arrays.  This helper accepts either representation and writes
// per-candidate photon pointing fields plus the pointing-only diphoton mass.
#ifndef FCCANALYSES_B2GAMMAGAMMA_POINTING_H
#define FCCANALYSES_B2GAMMAGAMMA_POINTING_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "ROOT/RVec.hxx"
#include "edm4hep/ClusterData.h"
#include "edm4hep/ReconstructedParticleData.h"
#include "b2gammagamma_candidate_builder.h"

namespace FCCAnalyses::B2GammaGammaPointing {

using ROOT::VecOps::RVec;
using FCCAnalyses::B2GammaGammaBuilder::Result;

struct PointingArrays {
  RVec<float> theta, phi, sigma_theta, sigma_phi;
  RVec<float> hit_x, hit_y, hit_z;
  RVec<int> valid;
};

inline PointingArrays from_arrays(const RVec<float>& theta,
                                  const RVec<float>& phi,
                                  const RVec<float>& sigma_theta,
                                  const RVec<float>& sigma_phi,
                                  const RVec<float>& hit_x,
                                  const RVec<float>& hit_y,
                                  const RVec<float>& hit_z,
                                  const RVec<int>& valid) {
  PointingArrays out;
  out.theta = theta; out.phi = phi;
  out.sigma_theta = sigma_theta; out.sigma_phi = sigma_phi;
  out.hit_x = hit_x; out.hit_y = hit_y; out.hit_z = hit_z;
  out.valid = valid;
  return out;
}

// Read pointing from the EFlowPhoton Cluster collection using the
// ReconstructedParticle cluster relation (ReconstructedParticles#0.index).
// Old k4SimDelphes converters leave Cluster pointing fields at zero; those
// photons get valid=0 and downstream pointing values are -999.
inline PointingArrays from_clusters(
    const RVec<edm4hep::ReconstructedParticleData>& reco,
    const RVec<edm4hep::ClusterData>& clusters,
    const RVec<int>& relation_index,
    const RVec<int>& relation_collection_id) {
  PointingArrays out;
  const size_t n = reco.size();
  out.theta.assign(n, -999.f); out.phi.assign(n, -999.f);
  out.sigma_theta.assign(n, -999.f); out.sigma_phi.assign(n, -999.f);
  out.hit_x.assign(n, -999.f); out.hit_y.assign(n, -999.f);
  out.hit_z.assign(n, -999.f); out.valid.assign(n, 0);
  for (size_t r = 0; r < n; ++r) {
    const auto& p = reco[r];
    for (unsigned k = p.clusters_begin;
         k < p.clusters_end && k < relation_index.size(); ++k) {
      const int idx = relation_index[k];
      if (idx < 0 || static_cast<size_t>(idx) >= clusters.size()) continue;
      const auto& c = clusters[static_cast<size_t>(idx)];
      const float sphi = std::sqrt(std::max(0.f, c.directionError.x));
      const float stheta = std::sqrt(std::max(0.f, c.directionError.z));
      if (!(sphi > 0.f) || !(stheta > 0.f) || !std::isfinite(c.iTheta) ||
          !std::isfinite(c.phi))
        continue;
      out.theta[r] = c.iTheta;
      out.phi[r] = c.phi;
      out.sigma_theta[r] = stheta;
      out.sigma_phi[r] = sphi;
      out.hit_x[r] = c.position.x;
      out.hit_y[r] = c.position.y;
      out.hit_z[r] = c.position.z;
      out.valid[r] = 1;
      break;
    }
  }
  return out;
}

struct Labels {
  std::vector<int> gg_pointing_valid;
  std::vector<int> gg_photon1_pointing_valid, gg_photon2_pointing_valid;
  std::vector<float> gg_mass_pointing;
  std::vector<float> gg_pointing_opening_angle;
  std::vector<float> gg_photon1_pointing_theta, gg_photon1_pointing_phi;
  std::vector<float> gg_photon1_pointing_sigma_theta,
      gg_photon1_pointing_sigma_phi;
  std::vector<float> gg_photon1_pointing_reco_angle_mrad;
  std::vector<float> gg_photon1_pointing_ip3d_mm,
      gg_photon1_pointing_ipxy_mm;
  std::vector<float> gg_photon1_pointing_hit_x_mm,
      gg_photon1_pointing_hit_y_mm, gg_photon1_pointing_hit_z_mm;
  std::vector<float> gg_photon2_pointing_theta, gg_photon2_pointing_phi;
  std::vector<float> gg_photon2_pointing_sigma_theta,
      gg_photon2_pointing_sigma_phi;
  std::vector<float> gg_photon2_pointing_reco_angle_mrad;
  std::vector<float> gg_photon2_pointing_ip3d_mm,
      gg_photon2_pointing_ipxy_mm;
  std::vector<float> gg_photon2_pointing_hit_x_mm,
      gg_photon2_pointing_hit_y_mm, gg_photon2_pointing_hit_z_mm;
};

inline double clamp_cos(double x) {
  return std::min(1., std::max(-1., x));
}

inline float angle_mrad(double ax, double ay, double az,
                        double bx, double by, double bz) {
  const double na = std::sqrt(ax * ax + ay * ay + az * az);
  const double nb = std::sqrt(bx * bx + by * by + bz * bz);
  if (!(na > 0.) || !(nb > 0.)) return -999.f;
  return static_cast<float>(
      1e3 * std::acos(clamp_cos((ax * bx + ay * by + az * bz) / (na * nb))));
}

inline bool unit_from_angles(float theta, float phi,
                             double& ux, double& uy, double& uz) {
  if (!std::isfinite(theta) || !std::isfinite(phi) ||
      !(theta > 0.f) || !(theta < static_cast<float>(M_PI)))
    return false;
  const double st = std::sin(theta);
  ux = st * std::cos(phi);
  uy = st * std::sin(phi);
  uz = std::cos(theta);
  return std::isfinite(ux) && std::isfinite(uy) && std::isfinite(uz);
}

// Impact parameters of the pointing line through the cluster hit, relative
// to the origin (Stage-1 B->gamma gamma has no reconstructed PV).  These are
// diagnostic line distances, not a decay length and not a significance.
inline void line_ip(double hx, double hy, double hz,
                    double ux, double uy, double uz,
                    float& ip3d, float& ipxy) {
  if (!std::isfinite(hx) || !std::isfinite(hy) || !std::isfinite(hz) ||
      std::abs(hx + 999.f) < 1e-3f || std::abs(hy + 999.f) < 1e-3f ||
      std::abs(hz + 999.f) < 1e-3f) {
    ip3d = -999.f; ipxy = -999.f; return;
  }
  const double cx = hy * uz - hz * uy;
  const double cy = hz * ux - hx * uz;
  const double cz = hx * uy - hy * ux;
  ip3d = static_cast<float>(std::sqrt(cx * cx + cy * cy + cz * cz));
  const double nt = std::hypot(ux, uy);
  ipxy = nt > 0. ? static_cast<float>(
      std::abs(hx * uy - hy * ux) / nt) : -999.f;
}

inline Labels label(const Result& c,
                    const PointingArrays& p) {
  Labels out;
  const size_t n = c.gg_mass.size();
  for (size_t i = 0; i < n; ++i) {
    const int i1 = c.gg_photon1_index[i];
    const int i2 = c.gg_photon2_index[i];
    const bool ok1 = i1 >= 0 && static_cast<size_t>(i1) < p.valid.size() &&
                     p.valid[i1] != 0;
    const bool ok2 = i2 >= 0 && static_cast<size_t>(i2) < p.valid.size() &&
                     p.valid[i2] != 0;
    double u1x = 0., u1y = 0., u1z = 0., u2x = 0., u2y = 0., u2z = 0.;
    bool ok1dir = ok1 && unit_from_angles(p.theta[i1], p.phi[i1],
                                          u1x, u1y, u1z);
    bool ok2dir = ok2 && unit_from_angles(p.theta[i2], p.phi[i2],
                                          u2x, u2y, u2z);
    float ip13 = -999.f, ip1t = -999.f, ip23 = -999.f, ip2t = -999.f;
    if (ok1dir)
      line_ip(p.hit_x[i1], p.hit_y[i1], p.hit_z[i1], u1x, u1y, u1z,
              ip13, ip1t);
    if (ok2dir)
      line_ip(p.hit_x[i2], p.hit_y[i2], p.hit_z[i2], u2x, u2y, u2z,
              ip23, ip2t);

    out.gg_photon1_pointing_valid.push_back(ok1dir ? 1 : 0);
    out.gg_photon2_pointing_valid.push_back(ok2dir ? 1 : 0);
    out.gg_pointing_valid.push_back(ok1dir && ok2dir ? 1 : 0);

    const float th1 = ok1dir ? p.theta[i1] : -999.f;
    const float ph1 = ok1dir ? p.phi[i1] : -999.f;
    const float st1 = ok1dir ? p.sigma_theta[i1] : -999.f;
    const float sp1 = ok1dir ? p.sigma_phi[i1] : -999.f;
    const float th2 = ok2dir ? p.theta[i2] : -999.f;
    const float ph2 = ok2dir ? p.phi[i2] : -999.f;
    const float st2 = ok2dir ? p.sigma_theta[i2] : -999.f;
    const float sp2 = ok2dir ? p.sigma_phi[i2] : -999.f;
    out.gg_photon1_pointing_theta.push_back(th1);
    out.gg_photon1_pointing_phi.push_back(ph1);
    out.gg_photon1_pointing_sigma_theta.push_back(st1);
    out.gg_photon1_pointing_sigma_phi.push_back(sp1);
    out.gg_photon2_pointing_theta.push_back(th2);
    out.gg_photon2_pointing_phi.push_back(ph2);
    out.gg_photon2_pointing_sigma_theta.push_back(st2);
    out.gg_photon2_pointing_sigma_phi.push_back(sp2);

    out.gg_photon1_pointing_reco_angle_mrad.push_back(
        ok1dir ? angle_mrad(c.gg_photon1_px[i], c.gg_photon1_py[i],
                            c.gg_photon1_pz[i], u1x, u1y, u1z) : -999.f);
    out.gg_photon2_pointing_reco_angle_mrad.push_back(
        ok2dir ? angle_mrad(c.gg_photon2_px[i], c.gg_photon2_py[i],
                            c.gg_photon2_pz[i], u2x, u2y, u2z) : -999.f);
    out.gg_photon1_pointing_ip3d_mm.push_back(ip13);
    out.gg_photon1_pointing_ipxy_mm.push_back(ip1t);
    out.gg_photon2_pointing_ip3d_mm.push_back(ip23);
    out.gg_photon2_pointing_ipxy_mm.push_back(ip2t);
    out.gg_photon1_pointing_hit_x_mm.push_back(ok1dir ? p.hit_x[i1] : -999.f);
    out.gg_photon1_pointing_hit_y_mm.push_back(ok1dir ? p.hit_y[i1] : -999.f);
    out.gg_photon1_pointing_hit_z_mm.push_back(ok1dir ? p.hit_z[i1] : -999.f);
    out.gg_photon2_pointing_hit_x_mm.push_back(ok2dir ? p.hit_x[i2] : -999.f);
    out.gg_photon2_pointing_hit_y_mm.push_back(ok2dir ? p.hit_y[i2] : -999.f);
    out.gg_photon2_pointing_hit_z_mm.push_back(ok2dir ? p.hit_z[i2] : -999.f);

    float m_pointing = -999.f;
    float opening = -999.f;
    if (ok1dir && ok2dir) {
      const double e1 = c.gg_photon1_energy[i];
      const double e2 = c.gg_photon2_energy[i];
      const double px = e1 * u1x + e2 * u2x;
      const double py = e1 * u1y + e2 * u2y;
      const double pz = e1 * u1z + e2 * u2z;
      const double e = e1 + e2;
      const double m2 = e * e - px * px - py * py - pz * pz;
      if (m2 > -1e-6) m_pointing = static_cast<float>(std::sqrt(std::max(0., m2)));
      opening = static_cast<float>(std::acos(clamp_cos(
          u1x * u2x + u1y * u2y + u1z * u2z)));
    }
    out.gg_mass_pointing.push_back(m_pointing);
    out.gg_pointing_opening_angle.push_back(opening);
  }
  return out;
}

}  // namespace FCCAnalyses::B2GammaGammaPointing

#endif
