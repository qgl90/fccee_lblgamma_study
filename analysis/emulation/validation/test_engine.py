"""C++ tests of the whole-event emulation. Run in the FCCAnalyses environment (validation/run_tests.sh).

Synthetic events check the physics rules one at a time; ``legacy`` checks on real events that, with the v3 settings,
the engine reproduces the frozen calo_container_emulation.h bit for bit; ``threads`` checks that results do not
depend on the number of threads.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import ROOT

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "analysis"))
from emulation import calo_container as calo  # noqa: E402

ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gInterpreter.AddIncludePath(str(calo.INCLUDE_DIR))
ROOT.gInterpreter.AddIncludePath(str(REPO / "analysis/studies"))


def declare(code):
    assert ROOT.gInterpreter.Declare(code), "C++ did not compile"


HELPERS = r"""
#include "calo_container.h"
namespace T {
using namespace FCCAnalyses;
using CaloResponse::Design;
using Mc = ROOT::VecOps::RVec<edm4hep::MCParticleData>;
using Reco = ROOT::VecOps::RVec<edm4hep::ReconstructedParticleData>;
using Ints = ROOT::VecOps::RVec<int>;
// photon of energy e from vertex (vx, 0, 0) mm towards the ECAL direction (eta, phi)
void photon(Mc& mc, double e, double eta, double phi, double vx = 0.) {
  edm4hep::MCParticleData p{};
  p.PDG = 22; p.generatorStatus = 1;
  p.momentum.x = e * std::cos(phi) / std::cosh(eta); p.momentum.y = e * std::sin(phi) / std::cosh(eta);
  p.momentum.z = e * std::tanh(eta); p.vertex.x = vx;
  mc.push_back(p);
}
CaloContainer::Event run(const Mc& mc, const Design& d, ULong64_t entry = 0) {
  Reco reco(2); reco[0].type = 0; reco[0].charge = 1; reco[0].energy = 7.f; reco[1].type = 22; reco[1].energy = 5.f;
  return CaloContainer::rebuild(reco, mc, {0, 1}, {0, 0}, {1}, {0}, {}, {}, entry, d);
}
}
"""
PERFECT = dict(name="t", stochastic=0., constant=0., electronics=0., angular=0., merge_mode="distance",
               merge_size=5., threshold_gev=2.)


def event(photons, **changes):
    mc = ROOT.T.Mc()
    for p in photons:
        ROOT.T.photon(mc, *p)
    entry = changes.pop("entry", 0)
    declare(f"namespace T {{ Design d{event.n} = {calo.cpp_design({**PERFECT, **changes})}; }}")
    design = getattr(ROOT.T, f"d{event.n}")
    event.n += 1
    return ROOT.T.run(mc, design, entry)


event.n = 0


def energies(ev):
    return [round(p.energy, 4) for p in ev.particles if p.type == 22]


def synthetic():
    # non-photons are copied, the input photon is replaced, links point to the seed photon
    ev = event([(10., 0.3, 0.2)])
    assert [p.type for p in ev.particles] == [0, 22] and energies(ev) == [10.]
    assert list(ev.selected_photons) == [1] and list(ev.electrons) == [0]
    assert (list(ev.assoc_reco), list(ev.assoc_mc)) == ([0, 1], [0, 0])
    # objects after a removed photon move up: muon and electron indices follow them
    declare("""namespace T { CaloContainer::Event shifted() { Mc mc; photon(mc, 10., 0., 0.); Reco reco(3);
        reco[0].type = 22; reco[0].energy = 5.f; reco[1].charge = 1; reco[1].energy = 7.f; reco[2].charge = -1; reco[2].energy = 8.f;
        reco[0].tracks_begin = reco[0].tracks_end = 2; reco[1].tracks_end = 1; reco[2].tracks_begin = 1; reco[2].tracks_end = 2;
        return CaloContainer::rebuild(reco, mc, {0}, {0}, {0}, {2}, {}, {}, 0, %s); } }""" % calo.cpp_design(PERFECT))
    ev = ROOT.T.shifted()
    muons = ROOT.FCCAnalyses.CaloContainer.remap(ROOT.VecOps.RVec("int")([1, 2, 0]), ev.new_index)
    assert list(ev.new_index) == [-1, 0, 1] and list(muons) == [0, 1] and list(ev.electrons) == [1]
    assert [round(ev.particles[i].energy, 3) for i in muons] == [7., 8.]
    # rebuilt photons have no track: their range starts past the last track, as in Delphes
    assert [(p.tracks_begin, p.tracks_end) for p in ev.particles] == [(0, 1), (1, 2), (2, 2)]
    # distance merging at R = 2250 mm: 1 mrad = 2.25 mm merges for a 5 mm cell, 4 mrad = 9 mm does not
    assert energies(event([(10., 0., 0.), (3., 0., 0.001)])) == [13.]
    assert energies(event([(10., 0., 0.), (3., 0., 0.004)])) == [10., 3.]
    # ... and follows the design's own ECAL radius: at 1000 mm, 4 mrad = 4 mm
    assert energies(event([(10., 0., 0.), (3., 0., 0.004)], geometry_r_mm=1000.)) == [13.]
    # tower merging: same 0.02 bin merges, neighbouring bin does not, however close
    tower = dict(merge_mode="tower", merge_size=0.02)
    assert energies(event([(10., 0.001, 0.001), (3., 0.019, 0.019)], **tower)) == [13.]
    assert energies(event([(10., 0.019, 0.001), (3., 0.021, 0.001)], **tower)) == [10., 3.]
    # threshold, efficiency and energy_max act on the photon list only; the cluster stays in the event
    ev = event([(10., 0., 0.), (1.5, 0., 1.)])
    assert energies(ev) == [10., 1.5] and len(ev.selected_photons) == 1
    assert len(event([(10., 0., 0.), (1.5, 0., 1.)], threshold_gev=0.2).selected_photons) == 2
    ev = event([(10., 0., 0.)], efficiency=0.)
    assert energies(ev) == [10.] and len(ev.selected_photons) == 0
    # ECAL significance removes the cluster; acceptance removes the photon
    assert energies(event([(1., 0., 0.)], electronics=1., ecal_min_significance=50.)) == []
    assert energies(event([(10., 2.5, 0.)], eta_max=2.4)) == []
    # displaced photon: flight keeps the true direction, impact points from the origin to the ECAL hit
    displaced = [(10., 0., math.pi / 2, 22.5)]
    for reference, expected in (("flight", 0.), ("impact", 0.01)):
        p = event(displaced, direction_reference=reference).particles[1]
        assert abs(p.momentum.x / p.energy - expected) < 1e-5, reference
    # tower mode: direction uniform in the hit tower
    for entry in range(20):
        p = event([(10. + entry, 0.011, 0.031)], angular=-1., direction_reference="impact", **tower).particles[1]
        assert 0. <= p.momentum.z / p.energy <= 0.0201 and 0.0199 <= p.momentum.y / p.momentum.x <= 0.0402
    # content seed ignores the entry number, legacy seed does not; design names give independent streams
    noisy = dict(stochastic=0.1)
    a, b = (energies(event([(10., 0., 0.)], entry=e, **noisy)) for e in (1, 2))
    assert a == b
    a, b = (energies(event([(10., 0., 0.)], entry=e, seed="event_entry", **noisy)) for e in (1, 2))
    assert a != b
    assert energies(event([(10., 0., 0.)], **noisy)) != energies(event([(10., 0., 0.)], **{**noisy, "name": "u"}))
    # widths: energy and angle resolution of 4000 different photons
    mc_energy = [10. + 1e-4 * i for i in range(4000)]
    declare("namespace T { std::pair<double,double> widths(const std::vector<double>& es, const Design& d) {"
            " double se = 0, sa = 0; for (double e : es) { Mc mc; photon(mc, e, 0., 0.);"
            " const auto q = CaloResponse::measure({0}, mc, CaloResponse::seed_for(CaloResponse::event_key(mc), 0, d.tag), d);"
            " se += std::pow(q.energy / e - 1., 2); sa += std::pow(q.momentum.z / q.energy, 2); }"
            " return {std::sqrt(se / es.size()), std::sqrt(sa / es.size())}; } }")
    d = {**PERFECT, "stochastic": 0.1, "constant": 0.01, "angular_a": 2., "angular_b": 1., "angular_c": 0.3}
    declare(f"namespace T {{ Design w = {calo.cpp_design(d)}; }}")
    es = ROOT.std.vector("double")(mc_energy)
    se, sa = ROOT.T.widths(es, ROOT.T.w)
    e0 = 10.2
    assert abs(se / math.hypot(0.1 / math.sqrt(e0), 0.01) - 1) < 0.05
    assert abs(sa / (1e-3 * math.sqrt(4 / e0 + 1 / e0 ** 2 + 0.09)) - 1) < 0.05
    print("synthetic: ok")


SAME = r"""
#include "calo_container_emulation.h"
namespace T {
template <class A, class B> int differences(const A& a, const B& b) {
  if (a.particles.size() != b.particles.size()) return 1000000;
  int n = 0;
  const auto same = [](float x, float y) { return std::memcmp(&x, &y, 4) == 0; };
  for (size_t i = 0; i < a.particles.size(); ++i) {
    const auto &p = a.particles[i], &q = b.particles[i];
    n += !(p.type == q.type && same(p.energy, q.energy) && same(p.momentum.x, q.momentum.x) &&
           same(p.momentum.y, q.momentum.y) && same(p.momentum.z, q.momentum.z) &&
           same(a.pointing_theta[i], b.pointing_theta[i]) && same(a.pointing_phi[i], b.pointing_phi[i]));
  }
  const auto ints = [](const auto& x, const auto& y) { return x.size() == y.size() && ROOT::VecOps::All(x == y); };
  n += !ints(a.selected_photons, b.selected_photons) + !ints(a.electrons, b.electrons) +
       !ints(a.assoc_reco, b.assoc_reco) + !ints(a.assoc_mc, b.assoc_mc);
  return n + (a.n_clusters != b.n_clusters) + (a.n_merged != b.n_merged) + (a.n_mc_photons != b.n_mc_photons);
}
}
"""


def legacy(path, events):
    import calo_container_emulation as old  # frozen engine
    declare(SAME)
    df = calo.ensure_inputs(ROOT.RDataFrame("events", path).Range(events))
    sums = {}
    for table in ("config/calo_designs_v3.json", "config/calo_designs_card_closure.json"):
        for name, design in calo.load_table(table).items():
            for pool in ("all", "linked"):
                row = {**design, "truth_pool": pool}
                tag = f"{name}_{pool}"
                df = df.Define(f"old_{tag}", old.expression(row))
                df = df.Define(f"new_{tag}", calo.event_expression({**row, "seed": "event_entry"}))
                df = df.Define(f"diff_{tag}", f"T::differences(old_{tag}, new_{tag})")
                df = df.Define(f"n_{tag}", f"new_{tag}.n_clusters")
                sums[tag] = (df.Sum(f"diff_{tag}"), df.Sum(f"n_{tag}"))
    result = {k: (int(a.GetValue()), int(b.GetValue())) for k, (a, b) in sums.items()}
    print(json.dumps(result))
    assert all(diff == 0 and n > 0 for diff, n in result.values())
    print(f"legacy: ok, {len(result)} settings identical")


def threads(path, table, name):
    design = calo.load(table, name)
    sums = []
    for n in (1, 4):
        ROOT.ROOT.EnableImplicitMT(n)
        df, view = calo.attach(ROOT.RDataFrame("events", path), design)
        df = df.Define("e", f"double s = 0; for (int i : {view.photons}) s += 1e3 * {view.particles}[i].energy; "
                            "return std::floor(s);").Define("np", f"{view.photons}.size()")
        a, b = df.Sum("e"), df.Sum("np")
        sums.append((a.GetValue(), int(b.GetValue())))
        ROOT.ROOT.DisableImplicitMT()
    print("threads 1 / 4:", sums)
    assert sums[0] == sums[1] and sums[0][1] > 0
    print("threads: ok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", help="EDM4hep file (<= 1000 events) for the real-event tests")
    ap.add_argument("--events", type=int, default=200)
    args = ap.parse_args()
    declare(HELPERS)
    synthetic()
    if args.input:
        legacy(args.input, args.events)
        threads(args.input, "config/calo_designs_v4.json", "idea_delphes")
