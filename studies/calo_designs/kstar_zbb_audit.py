#!/usr/bin/env python3
"""Small independent audit of cached preliminary-BDT Zbb outputs, not a new training."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot
from scipy.stats import chi2

from kstar_calo_templates import winners
from kstar_mass_fit import BS_MASS, BD_MASS, KSTAR_MASS, REPO


DEFAULT = Path('/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/zbb_v5_bdt_kst')
CUTS = (.05, .5, .9, .95, .99, .995, .999)
CLASSES = ('matched_bd_overlap', 'phi_like', 'other_unresolved')


def inspect(files, storage_hash, *, max_rows, kpi_half_window):
    counts = {c: Counter() for c in CUTS}
    near_bs = {c: Counter() for c in CUTS}
    manifest = []
    stored = 0
    for file in files:
        with uproot.open(file) as f:
            t = f['events']
            if stored + t.num_entries > max_rows:
                break  # never count only a fraction of a chunk against its full exposure
            meta = json.loads(Path(str(file)+'.bdt.json').read_text())
            md = meta['model_sha256']
            if md != storage_hash or float(meta['cut']) != CUTS[0]:
                raise ValueError(f'different storage model or cut: {file}')
            a = t.arrays(['bk_mass', 'bk_kst_mass', 'bk_bdt_score', 'bk_truth_matched', 'bk_kaon_index',
                          'bk_pion_index', 'bk_photon_index', 'reco_mc_pdg', 'reco_mc_parent_pdg', 'reco_mc_parent_index'])
            stored += t.num_entries
            n = int(f['eventsProcessed'].member('fVal'))
            manifest.append({'chunk': file.name, 'uuid': str(f.file.uuid), 'input_events': n, 'stored_events': t.num_entries})
        p, k, g = a.bk_pion_index, a.bk_kaon_index, a.bk_photon_index
        pdg, pp, pi = a.reco_mc_pdg, a.reco_mc_parent_pdg, a.reco_mc_parent_index
        phi = ((abs(pdg[k]) == 321) & (pdg[k] == -pdg[p]) & (pp[k] == 333) & (pi[k] == pi[p]) &
               (pdg[g] == 22) & (abs(pp[g]) == 531))
        for cut in CUTS:
            # Apply the score cut and then rank, as multiple candidates can survive in an event.
            m = ak.where(a.bk_bdt_score > cut, a.bk_mass, -1.)
            idx = winners(m, a.bk_kst_mass, 5., 5.6, kpi_half_window=kpi_half_window)
            sm = a.bk_truth_matched[idx] == 1
            ph = ~sm & phi[idx]
            bs_window = abs(m[idx]-BS_MASS) < (BS_MASS-BD_MASS)/2
            for key, mask in zip(CLASSES, (sm, ph, ~(sm|ph)), strict=True):
                counts[cut][key] += int(ak.sum(mask))
                near_bs[cut][key] += int(ak.sum(mask & bs_window))
    return counts, near_bs, manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--study', type=Path, default=DEFAULT)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--kpi-width-mev', type=int, choices=(100, 200), default=200, help='full width around PDG K*(892) mass')
    a = ap.parse_args()
    paths = sorted((a.study/'stage1/zbb').glob('chunk_*.root'), key=lambda p: int(p.stem.split('_')[-1]))
    if not paths:
        raise FileNotFoundError(a.study/'stage1/zbb')
    model = a.study/'model/model.json'
    model_hash = hashlib.sha256(model.read_bytes()).hexdigest()
    selected = [paths[i] for i in np.linspace(0, len(paths)-1, min(10,len(paths)), dtype=int)]
    half = a.kpi_width_mev/2000
    counts, near, files = inspect(selected, model_hash, max_rows=1000, kpi_half_window=half)
    n = sum(f['input_events'] for f in files)
    ref = json.loads((REPO/'config/radiative_flavour_reference.json').read_text())['published_fcc_benchmark']
    weight = 1e12*ref['z_hadronic_bf']*ref['r_b']/n

    def rates(c):
        return {k: {'raw': v, 'expected_1T': weight*v,
                    'poisson_95pct_upper_1T': weight*.5*chi2.ppf(.95, 2*(v+1))} for k, v in c.items()}

    out = {'scope': 'Bounded held-out nominal-IDEA audit of archived preliminary-BDT scores. Other includes combinatorics and unresolved physics cross-feed; not a pure combinatorial estimate. No per-calorimeter background or training result.',
           'model_sha256': model_hash, 'archive_files_listed': len(paths), 'files': files, 'input_events': n,
           'event_weight_1T': weight, 'kpi_window_gev': [KSTAR_MASS-half, KSTAR_MASS+half],
           'mass_window_gev': [5., 5.6], 'cuts': {str(c): {'fit_window': rates(counts[c]), 'near_bs': rates(near[c])} for c in CUTS}}
    a.out.write_text(json.dumps(out, indent=2)+'\n')
    print(f"{len(files)} independently scored chunks cover {n:,} Zbb collisions")


if __name__ == '__main__':
    main()
