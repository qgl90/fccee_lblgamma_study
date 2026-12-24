"""Map Stage 1 rows to entries of the central (input) EDM4hep file.

Stage 1 defines event_entry = rdfentry_. With --ncpus > 1 (all Condor jobs: --ncpus 4) RDataFrame's
rdfentry_ is NOT the input tree entry: it matches inside the first cluster only and then jumps by
cluster-dependent offsets (found 2026-12-06 on zbb_v5_mva_gg chunk 0: 87 of 2,401 rows correct).
event_entry is still a valid row label (BDT split hash), but must not be used to read the input file.

Fingerprint per Stage 1 row: (number of reco particles = len(reco_mc_index), index of one candidate
daughter, its float32 energy). Matched against ReconstructedParticles.energy of the central file and
validated with the Stage 1 truth link (reco_mc_index[daughter]) against MCRecoAssociations.
"""
import collections

import awkward as ak
import numpy as np

E_BR = "ReconstructedParticles/ReconstructedParticles.energy"
AREC = "MCRecoAssociations#0/MCRecoAssociations#0.index"
ASIM = "MCRecoAssociations#1/MCRecoAssociations#1.index"


class CentralIndex:
    def __init__(self, tree):
        self.energy = tree[E_BR].array()
        self.n = ak.to_numpy(ak.num(self.energy))
        self.tree = tree
        self.by_n = collections.defaultdict(list)
        for j, k in enumerate(self.n):
            self.by_n[int(k)].append(j)
        self.by_n = {k: np.asarray(v) for k, v in self.by_n.items()}
        self.stats = collections.Counter()

    def find(self, n_reco, idx, energy, mc_index=None):
        """Central entry for one Stage 1 row, or -1 (counted in self.stats)."""
        cand = self.by_n.get(int(n_reco))
        if cand is None or idx < 0 or idx >= n_reco:
            self.stats["none"] += 1
            return -1
        e = ak.to_numpy(self.energy[cand][:, int(idx)]).astype(np.float32)
        hit = cand[e == np.float32(energy)]
        if len(hit) > 1 and mc_index is not None:
            hit = np.asarray([j for j in hit if self._mc_ok(j, idx, mc_index)])
        if len(hit) != 1:
            self.stats["ambiguous" if len(hit) else "none"] += 1
            return -1
        j = int(hit[0])
        if mc_index is not None and int(mc_index) >= 0 and not self._mc_ok(j, idx, mc_index):
            self.stats["truth_mismatch"] += 1
            return -1
        self.stats["unique"] += 1
        return j

    def _mc_ok(self, j, idx, mc_index):
        a = self.tree.arrays([AREC, ASIM], entry_start=j, entry_stop=j + 1, how=tuple)
        sims = [s for r, s in zip(ak.to_list(a[0][0]), ak.to_list(a[1][0])) if r == idx]
        return int(mc_index) in sims or (int(mc_index) < 0 and not sims)
