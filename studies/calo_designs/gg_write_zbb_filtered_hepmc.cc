// Generate inclusive Z -> b bbar events with the central-style Pythia +
// EvtGen B-hadron decay chain, retain only a truth-level high-BDT-like
// topology, and write HepMC2.  Every generated attempt is counted; the output
// summary records attempts and the truth-filter yields, so the retained sample
// is normalized as N_Z B_Zbb * retained / attempts.
//
// The filter is deliberately truth-only and loose.  It is not a selection:
// it exists to make a 10x central-like inclusive Z->bb campaign feasible by
// applying Delphes only to events that can plausibly enter the high-BDT tail.
// All actual candidate building and BDT scoring remain truth-blind.
#include <HepMC3/WriterAsciiHepMC2.h>
#include <Pythia8/Pythia.h>
#include <Pythia8Plugins/HepMC3.h>

#include <EvtGen/EvtGen.hh>
#include <EvtGenBase/EvtAbsRadCorr.hh>
#include <EvtGenBase/EvtDecayBase.hh>
#include <EvtGenBase/EvtMTRandomEngine.hh>
#include <EvtGenBase/EvtPDL.hh>
#include <EvtGenBase/EvtParticle.hh>
#include <EvtGenBase/EvtParticleFactory.hh>
#include <EvtGenBase/EvtRandom.hh>
#include <EvtGenBase/EvtVector4R.hh>
#include <EvtGenExternal/EvtExternalGenList.hh>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kMinPhotonE = 0.20;   // GeV, cluster constituents
constexpr double kMinClusterE = 2.5;   // GeV, truth neutral cluster
constexpr double kClusterDeltaR = 0.05; // loose truth cluster radius
constexpr double kMaxExtraNeutralE = 8.0;
constexpr double kMaxAbsEta = 3.0;     // loose IDEA acceptance
constexpr double kMassLo = 4.35;       // GeV, loose around B0/Bs
constexpr double kMassHi = 6.25;
constexpr double kMinPairEnergy = 10.0;

// B-hadron species decayed by EvtGen in the published central Z -> bb chain.
const std::vector<int> kBHAdrons = {
    511, 521, 531, 541, 5122, 5132, 5142, 5232, 5242, 5332, 5342,
    5412, 5414, 5422, 5424, 5432, 5434, 5442, 5444, 5512, 5514,
    5522, 5524, 5532, 5534, 5542, 5544};

bool isBHadron(int id) {
  const int a = std::abs(id);
  return std::find(kBHAdrons.begin(), kBHAdrons.end(), a) != kBHAdrons.end();
}
bool isBExcited(int id) {
  const int a = std::abs(id);
  return a == 513 || a == 523 || a == 533 || a == 543;
}

struct P4 {
  double px = 0., py = 0., pz = 0., e = 0.;
};
P4 operator+(const P4& a, const P4& b) {
  return {a.px + b.px, a.py + b.py, a.pz + b.pz, a.e + b.e};
}
P4& operator+=(P4& a, const P4& b) {
  a.px += b.px; a.py += b.py; a.pz += b.pz; a.e += b.e;
  return a;
}
double p3(const P4& p) { return std::sqrt(p.px * p.px + p.py * p.py + p.pz * p.pz); }
double etaOf(const P4& p) {
  const double pt = std::hypot(p.px, p.py);
  return pt > 0. ? std::asinh(p.pz / pt) : 1e9;
}
double phiOf(const P4& p) { return std::atan2(p.py, p.px); }
double deltaR(const P4& a, const P4& b) {
  const double dphi = std::remainder(phiOf(a) - phiOf(b), 2. * M_PI);
  return std::hypot(etaOf(a) - etaOf(b), dphi);
}
double cosOpening(const P4& a, const P4& b) {
  const double na = p3(a), nb = p3(b);
  return (na > 0. && nb > 0.) ? (a.px * b.px + a.py * b.py + a.pz * b.pz) / (na * nb) : 1.;
}
double diphotonMass(const P4& a, const P4& b) {
  const double m2 = std::max(0.0, 2. * a.e * b.e * (1. - cosOpening(a, b)));
  return std::sqrt(m2);
}
double dot(const P4& a, const P4& b) {
  return a.px * b.px + a.py * b.py + a.pz * b.pz;
}

// Central Pythia+EvtGen interface behavior: hadronize the Pythia parton event,
// then decay every final b hadron through EvtGen and append the decay tree.
void updateEvent(Pythia8::Particle* part, EvtParticle* evtPart, Pythia8::Event& event) {
  std::vector<std::pair<EvtParticle*, int>> stack{{evtPart, part->index()}};
  while (!stack.empty()) {
    EvtParticle* egMom = stack.back().first;
    const int iMom = stack.back().second;
    stack.pop_back();
    Pythia8::Particle* pyMom = &event[iMom];
    if (egMom->getNDaug() <= 0) continue;
    pyMom->daughters(event.size(), event.size() + egMom->getNDaug() - 1);
    pyMom->statusNeg();
    const Pythia8::Vec4 vProd = pyMom->vDec();
    for (int iDtr = 0; iDtr < egMom->getNDaug(); ++iDtr) {
      EvtParticle* egDtr = egMom->getDaug(iDtr);
      const int id = egDtr->getPDGId();
      const EvtVector4R p = egDtr->getP4Lab();
      const int idx = event.append(id, 93, iMom, 0, 0, 0, 0, 0, p.get(1), p.get(2), p.get(3),
                                   p.get(0), egDtr->mass());
      Pythia8::Particle* pyDtr = &event.back();
      pyDtr->vProd(vProd);
      pyDtr->tau(egDtr->getLifetime());
      if (egDtr->getNDaug() > 0) stack.emplace_back(egDtr, idx);
    }
  }
}

void decayBHadrons(Pythia8::Pythia& pythia, EvtGen& evtgen) {
  Pythia8::Event& event = pythia.event;
  const int initialSize = event.size();
  for (int i = 0; i < initialSize; ++i) {
    Pythia8::Particle* part = &event[i];
    if (!part->isFinal() || part->status() == 93 || part->status() == 94) continue;
    if (!isBHadron(part->id())) continue;
    EvtParticle* evtPart = EvtParticleFactory::particleFactory(
        EvtPDL::evtIdFromStdHep(part->id()),
        EvtVector4R(part->e(), part->px(), part->py(), part->pz()));
    evtPart->setDiagonalSpinDensity();
    evtgen.generateDecay(evtPart);
    part->tau(evtPart->getLifetime());
    updateEvent(part, evtPart, event);
    evtPart->deleteTree();
  }
}

// Final-state parent chain helpers.
int mother(const Pythia8::Event& event, int idx) {
  if (idx <= 0 || idx >= event.size()) return -1;
  const int m = event[idx].mother1();
  return (m > 0 && m < event.size()) ? m : -1;
}
int findNeutralMesonAncestor(const Pythia8::Event& event, int idx, int& mesonIdx) {
  mesonIdx = -1;
  int cur = idx;
  for (int depth = 0; depth < 30; ++depth) {
    const int m = mother(event, cur);
    if (m <= 0) break;
    const int a = std::abs(event[m].id());
    if (a == 111 || a == 221) { mesonIdx = m; return a; }
    cur = m;
  }
  return 0;
}
bool hasBAncestor(const Pythia8::Event& event, int idx) {
  int cur = idx;
  for (int depth = 0; depth < 30; ++depth) {
    const int m = mother(event, cur);
    if (m <= 0) return false;
    if (isBHadron(event[m].id())) return true;
    cur = m;
  }
  return false;
}
bool isDirectBPhoton(const Pythia8::Event& event, int photonIdx) {
  // Allow a B* -> B gamma or B -> gamma X immediate decay: the photon's
  // nearest b-hadron ancestor is a B meson/baryon and there is no neutral
  // meson (pi0/eta) in between.
  int cur = photonIdx;
  for (int depth = 0; depth < 8; ++depth) {
    const int m = mother(event, cur);
    if (m <= 0) return false;
    const int a = std::abs(event[m].id());
    if (a == 111 || a == 221) return false;
    if (isBHadron(a) || isBExcited(a)) return true;
    // Continue through excited b hadrons to reach a B hadron or meson ancestor.
    cur = m;
  }
  return false;
}

struct NeutralCluster {
  P4 p;
  bool directB = false;
  bool mergedMeson = false;
  int mesonPdg = 0;
  int nPhotons = 0;
};

struct FilterCounters {
  long long attempts = 0, pass = 0;
  long long noVisible = 0, noNeutralPair = 0, noDirectB = 0, massFail = 0;
  long long mergedMesonPair = 0, directOnlyPair = 0;
};

bool truthFilter(const Pythia8::Event& event, FilterCounters& c,
                 std::vector<NeutralCluster>* clustersOut = nullptr) {
  ++c.attempts;
  // Visible final particles for the thrust axis; exclude neutrinos.
  std::vector<P4> visible;
  visible.reserve(event.size());
  P4 highest;
  for (int i = 1; i < event.size(); ++i) {
    const auto& q = event[i];
    if (!q.isFinal()) continue;
    const int a = std::abs(q.id());
    if (a == 12 || a == 14 || a == 16) continue;
    P4 p{q.px(), q.py(), q.pz(), q.e()};
    if (p3(p) <= 0. || p.e <= 0.) continue;
    visible.push_back(p);
    if (p3(p) > p3(highest)) highest = p;
  }
  if (visible.empty()) { ++c.noVisible; return false; }
  P4 axis = highest;
  const double an = p3(axis);
  axis.px /= an; axis.py /= an; axis.pz /= an;
  for (int iter = 0; iter < 40; ++iter) {
    P4 sum;
    for (const P4& p : visible) {
      const double s = dot(p, axis);
      const double sign = s >= 0. ? 1. : -1.;
      sum.px += sign * p.px; sum.py += sign * p.py; sum.pz += sign * p.pz;
    }
    const double sn = p3(sum);
    if (sn <= 0.) break;
    const double nx = sum.px / sn, ny = sum.py / sn, nz = sum.pz / sn;
    const double conv = nx * axis.px + ny * axis.py + nz * axis.pz;
    axis.px = nx; axis.py = ny; axis.pz = nz;
    if (conv > 0.99999) break;
  }

  // Reconstruct loose truth neutral clusters by angular proximity, matching
  // the calorimeter's merged-shower topology rather than a single pi0.
  struct TruthPhoton { P4 p; bool directB; bool fromMeson; int mesonPdg; };
  std::vector<TruthPhoton> photons;
  for (int i = 1; i < event.size(); ++i) {
    const auto& q = event[i];
    if (!q.isFinal() || q.id() != 22) continue;
    P4 p{q.px(), q.py(), q.pz(), q.e()};
    if (p.e < kMinPhotonE || p3(p) <= 0.) continue;
    int mesonIdx = -1;
    const int mesonPdg = findNeutralMesonAncestor(event, i, mesonIdx);
    TruthPhoton tp{p, false, mesonPdg != 0, mesonPdg};
    if (mesonPdg == 0) tp.directB = isDirectBPhoton(event, i);
    photons.push_back(tp);
  }
  std::sort(photons.begin(), photons.end(), [](const TruthPhoton& a, const TruthPhoton& b) {
    return a.p.e > b.p.e;
  });
  std::vector<NeutralCluster> clusters;
  for (const TruthPhoton& tp : photons) {
    NeutralCluster* best = nullptr;
    double bestDr = kClusterDeltaR;
    for (auto& cl : clusters) {
      const double dr = deltaR(cl.p, tp.p);
      if (dr < bestDr) { bestDr = dr; best = &cl; }
    }
    if (best == nullptr) {
      NeutralCluster nc;
      nc.p = tp.p;
      nc.directB = tp.directB;
      nc.mergedMeson = tp.fromMeson;
      nc.mesonPdg = tp.mesonPdg;
      nc.nPhotons = 1;
      clusters.push_back(nc);
    } else {
      best->p += tp.p;
      best->directB |= tp.directB;
      best->mergedMeson |= tp.fromMeson;
      if (tp.mesonPdg) best->mesonPdg = tp.mesonPdg;
      ++best->nPhotons;
    }
  }
  std::vector<NeutralCluster> accepted;
  accepted.reserve(clusters.size());
  for (const auto& cl : clusters) {
    if (cl.p.e < kMinClusterE || p3(cl.p) <= 0.) continue;
    if (std::abs(etaOf(cl.p)) > kMaxAbsEta) continue;
    accepted.push_back(cl);
  }
  std::sort(accepted.begin(), accepted.end(), [](const NeutralCluster& a, const NeutralCluster& b) {
    return a.p.e > b.p.e;
  });
  clusters.swap(accepted);
  if (clustersOut) *clustersOut = clusters;
  bool anyPair = false, anyDirectB = false, anyMass = false;
  if (clusters.size() >= 2) {
    // Require the two leading neutral clusters: the high-BDT tail has almost
    // all neutral energy in the diphoton candidate.
    const NeutralCluster& a = clusters[0];
    const NeutralCluster& b = clusters[1];
    double extraE = 0.;
    for (size_t k = 2; k < clusters.size(); ++k) extraE += clusters[k].p.e;
    const double sa = dot(a.p, axis), sb = dot(b.p, axis);
    if (sa * sb > 0. && a.p.e + b.p.e >= kMinPairEnergy) anyPair = true;
    if (anyPair) {
      if (a.directB || b.directB) anyDirectB = true;
      else ++c.noDirectB;
      const double m = diphotonMass(a.p, b.p);
      if (anyDirectB && m >= kMassLo && m <= kMassHi) anyMass = true;
      else if (anyDirectB) ++c.massFail;
      if (anyPair && anyDirectB && anyMass && extraE <= kMaxExtraNeutralE) {
        if ((a.mergedMeson && !a.directB) || (b.mergedMeson && !b.directB)) ++c.mergedMesonPair;
        else ++c.directOnlyPair;
        ++c.pass;
        return true;
      }
    }
  }
  if (!anyPair) ++c.noNeutralPair;
  return false;
}

std::string jsonEscape(const std::string& text) {
  std::string out;
  for (char ch : text) {
    if (ch == '\\') out += "\\\\";
    else if (ch == '"') out += "\\\"";
    else out += ch;
  }
  return out;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 7) {
    std::cerr << "usage: gg_write_zbb_filtered_hepmc CARD SEED ATTEMPTS OUTPUT.hepmc "
                 "EVT_PDL INCLUSIVE.DEC\n";
    return 2;
  }
  try {
    const std::string card = argv[1];
    const int seed = std::stoi(argv[2]);
    const long long maxAttempts = std::stoll(argv[3]);
    const std::string output = argv[4];
    const std::string pdl = argv[5], decayFile = argv[6];
    if (seed < 1 || seed > 900000000 || maxAttempts < 1)
      throw std::runtime_error("invalid seed or attempt count");
    for (const std::string& path : {output, output + ".summary.json"})
      if (std::filesystem::exists(path))
        throw std::runtime_error("refusing to overwrite " + path);

    Pythia8::Pythia pythia;
    if (!pythia.readFile(card)) throw std::runtime_error("cannot read " + card);
    if (!pythia.readString("Random:setSeed = on") ||
        !pythia.readString("Random:seed = " + std::to_string(seed)))
      throw std::runtime_error("cannot set Pythia seed");
    if (!pythia.init()) throw std::runtime_error("Pythia initialisation failed");

    EvtExternalGenList genList(false, "", "gamma", true);
    EvtAbsRadCorr* radCorr = genList.getPhotosModel();
    std::list<EvtDecayBase*> models = genList.getListOfModels();
    EvtRandomEngine* engine = new EvtMTRandomEngine(static_cast<unsigned int>(seed));
    EvtRandom::setRandomEngine(engine);
    EvtGen evtgen(decayFile.c_str(), pdl.c_str(), engine, radCorr, &models);

    const std::string tmpOutput = output + ".partial";
    const std::string tmpJson = output + ".summary.json.partial";
    HepMC3::Pythia8ToHepMC3 convert;
    HepMC3::WriterAsciiHepMC2 writer(tmpOutput.c_str());
    writer.set_precision(16);

    FilterCounters counters;
    const auto start = std::chrono::steady_clock::now();
    long long failures = 0, retained = 0;
    while (counters.attempts < maxAttempts) {
      if (!pythia.next()) {
        if (++failures > 20) throw std::runtime_error("too many generator failures");
        continue;
      }
      pythia.forceHadronLevel(false);
      decayBHadrons(pythia, evtgen);
      if (!truthFilter(pythia.event, counters)) continue;
      HepMC3::GenEvent event;
      if (!convert.fill_next_event(pythia, &event, retained))
        throw std::runtime_error("HepMC conversion failed");
      writer.write_event(event);
      if (writer.failed()) throw std::runtime_error("HepMC write failed");
      ++retained;
    }
    writer.close();
    const auto stop = std::chrono::steady_clock::now();
    const double seconds = std::chrono::duration<double>(stop - start).count();

    std::ofstream js(tmpJson);
    js << std::setprecision(17);
    js << "{\n"
       << "  \"name\": \"gg_write_zbb_filtered_hepmc\",\n"
       << "  \"status\": \"filtered_truth_preselection_not_a_selection\",\n"
       << "  \"seed\": " << seed << ",\n"
       << "  \"attempts\": " << counters.attempts << ",\n"
       << "  \"retained\": " << retained << ",\n"
       << "  \"filter_efficiency\": "
       << static_cast<double>(retained) / std::max(1LL, counters.attempts) << ",\n"
       << "  \"failures\": " << failures << ",\n"
       << "  \"seconds\": " << seconds << ",\n"
       << "  \"events_per_second\": " << counters.attempts / std::max(1e-9, seconds) << ",\n"
       << "  \"stage_counts\": {\"no_visible\": " << counters.noVisible
       << ", \"no_neutral_pair\": " << counters.noNeutralPair
       << ", \"no_direct_b\": " << counters.noDirectB
       << ", \"mass_fail\": " << counters.massFail
       << ", \"merged_meson_pair\": " << counters.mergedMesonPair
       << ", \"direct_only_pair\": " << counters.directOnlyPair << "},\n"
       << "  \"filter\": {\n"
       << "    \"description\": \"truth-level neutral-cluster prefilter; keeps events with a same-hemisphere neutral pair, at least one direct b-hadron photon, and 4.35 < m(cluster pair) < 6.25 GeV\",\n"
       << "    \"min_photon_energy_gev\": " << kMinPhotonE << ",\n"
       << "    \"min_cluster_energy_gev\": " << kMinClusterE << ",\n"
       << "    \"cluster_delta_r\": " << kClusterDeltaR << ",\n"
       << "    \"max_extra_neutral_energy_gev\": " << kMaxExtraNeutralE << ",\n"
       << "    \"max_abs_eta\": " << kMaxAbsEta << ",\n"
       << "    \"mass_window_gev\": [" << kMassLo << ", " << kMassHi << "],\n"
       << "    \"min_pair_energy_gev\": " << kMinPairEnergy << "\n"
       << "  },\n"
       << "  \"inputs\": {\"card\": \"" << jsonEscape(card)
       << "\", \"decay_file\": \"" << jsonEscape(decayFile)
       << "\", \"pdl\": \"" << jsonEscape(pdl) << "\"},\n"
       << "  \"normalization\": \"N_Z B_Zbb * sum(selected)/(attempts), with attempts the denominator\"\n"
       << "}\n";
    js.close();
    std::filesystem::rename(tmpOutput, output);
    std::filesystem::rename(tmpJson, output + ".summary.json");
    std::cout << "attempts=" << counters.attempts << " retained=" << retained
              << " seconds=" << seconds << '\n';
  } catch (const std::exception& err) {
    std::cerr << err.what() << '\n';
    return 1;
  }
  return 0;
}
