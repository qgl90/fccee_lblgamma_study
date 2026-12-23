#!/usr/bin/env python3
"""Reapply neutral vetoes to frozen charged-BDT candidates without inspecting truth."""

import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path

import numpy as np
import uproot

from central_loose import RP, M_PI0, PI0_WINDOW, PHOTON_MIN_ENERGY, _diphoton_mass, delta_phi, eta_of, thrust_axis
from central_loose_report import count

MOM = ('momentum.x', 'momentum.y', 'momentum.z')
TYPE, ENERGY = RP+'type', RP+'energy'

WINDOW_SOURCE = Path(__file__).resolve().parents[2] / 'docs/data/gg_pi0_veto_designs_angular_20261206.json'
SCANS = (('legacy_pi0', PHOTON_MIN_ENERGY), ('corrected_pi0', PHOTON_MIN_ENERGY),
         ('pi0_eta_e500', .5), ('pi0_eta_e200', .2), ('pi0_eta_e050', .05))
FIELDS = [TYPE, ENERGY, *(RP+x for x in MOM)]


def masses(row, event):
    i = count(row['photon_rp_index'])
    e, t = event[ENERGY], event[TYPE]
    px, py, pz = (np.asarray(event[RP+k], float) for k in MOM)
    if t[i] != 22 or not np.isclose(e[i], float(row['photon_e']), atol=1e-5, rtol=0):
        raise ValueError('frozen candidate disagrees with the reconstructed photon')
    _, axis = thrust_axis(px, py, pz)
    hemi = px*axis[0]+py*axis[1]+pz*axis[2] >= 0.
    eta, phi = eta_of(px[i],py[i],pz[i]), math.atan2(py[i],px[i])
    for j in range(len(e)):
        if i != j and t[j] == 22 and e[j] >= .05 and hemi[i] == hemi[j]:
            etaj, phij = eta_of(px[j],py[j],pz[j]), math.atan2(py[j],px[j])
            # Only the frozen BDT replay uses the historical eta-as-angle proxy.
            h = math.sin(0.5*(eta-etaj))**2 + math.sin(0.5*delta_phi(phi,phij))**2
            legacy = 2.*math.sqrt(e[i]*e[j])*min(1., math.sqrt(h))
            mass = _diphoton_mass(e[i],eta,phi,e[j],etaj,phij)
            yield e[j], legacy, mass


def scan(sample, windows):
    files = defaultdict(list)
    for row in sample:
        files[row['source']].append(row)
    vetoed = Counter()
    tags = []
    for path, rows in files.items():
        with uproot.open(path) as f:
            t = f['events']
            # Only the selected events and reconstructed momenta are examined.
            for row in rows:
                entry = count(row['event_entry'])
                arrays = t.arrays(FIELDS,entry_start=entry,entry_stop=entry+1,how=dict)
                pairs = list(masses(row,{k:v[0].to_list() for k,v in arrays.items()}))
                by_gate = {}
                for gate, threshold in SCANS:
                    if gate in ('legacy_pi0','corrected_pi0'):
                        col = 1 if gate == 'legacy_pi0' else 2
                        by_gate[gate] = ['pi0'] if any(p[0] >= threshold and 0. < p[col] and abs(p[col]-M_PI0) <= PI0_WINDOW
                                                       for p in pairs) else []
                    else:
                        by_gate[gate] = sorted(k for k, (a,b) in windows.items()
                                               if any(e >= threshold and a < m < b for e,_,m in pairs))
                    vetoed[gate] += bool(by_gate[gate])
                if bool(by_gate['legacy_pi0']) == bool(float(row['pass_pi0veto'])):
                    raise ValueError(f'{path}:{entry}: nominal veto does not reproduce')
                tags.append(dict(source=path, event_entry=entry, tags=by_gate))
    return dict(input=len(sample), retained={k:len(sample)-vetoed[k] for k,_ in SCANS},events=tags)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('central_roster',type=Path)
    p.add_argument('signal_response',type=Path)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    central=json.loads(a.central_roster.read_text())
    sig=json.loads(a.signal_response.read_text())
    windows=json.loads(WINDOW_SOURCE.read_text())['configs']['idea_delphes|tower (closure)']['windows_gev']
    out=dict(central=scan(central,windows), e=scan(sig['e']['selected_rows'],windows), mu=scan(sig['mu']['selected_rows'],windows),
             mass_windows=windows, partner_thresholds_gev=dict(SCANS),
             note='Selection ablation on fixed parent events and candidates; not retuned BDT or detector simulation. Soft eflow and diphoton-calibrated window transfer not validated for data.')
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
