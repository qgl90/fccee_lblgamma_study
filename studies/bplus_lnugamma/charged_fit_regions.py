#!/usr/bin/env python3
"""Build mutually exclusive mass/score templates for the charged fit and control region."""

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

import numpy as np

from central_loose_report import count
from kinematics import B_MASS

COMPONENTS = {
    'same_B_pi0': 'same_B_pi0',
    'same_B_eta': 'same_B_eta_other_neutral',
    'same_B_other_neutral_meson': 'same_B_eta_other_neutral',
    'b_lepton_bjet_fragment_photon': 'b_jet_fragmentation',
}
MASS_EDGES = (0., 3., 4.3, 4.8, B_MASS, 5.6, 7., 10., math.inf)


def templates(path, threshold):
    score_edges=(0.,.5,.9,threshold,1.)
    groups=defaultdict(list)
    seen=set()
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key=(row['input_file'],count(row['event_entry']))
            if key in seen:
                raise ValueError(f'{key}: repeated event would overlap the fit categories')
            seen.add(key)
            veto=count(row['pass_neutral_veto_500'])
            if veto not in (0,1):
                raise ValueError(f'{key}: invalid neutral-veto flag')
            region='pass' if veto else 'neutral_tag'
            component=row['component']
            if component=='central':
                component=COMPONENTS.get(row['mc_pair_class'],'other_central')
            groups[(row['channel'],region,component)].append((float(row['m_corr']),float(row['bdt_score'])))
    out={}
    for (channel,region,component), rows in sorted(groups.items()):
        masses,scores=zip(*rows)
        h=np.histogram2d(masses,scores,bins=(MASS_EDGES,score_edges))[0].astype(int)
        if h.sum()!=len(rows):
            raise ValueError('template lost events outside the binning')
        out.setdefault(channel,{}).setdefault(region,{})[component]=h.tolist()
    return dict(templates=out,events=len(seen),mass_edges_gev=[x if math.isfinite(x) else 'inf' for x in MASS_EDGES],
                score_edges=score_edges,threshold=threshold,
                note='Unweighted independent MC counts; unit entries, unique top candidates, veto pass and tag mutually exclusive. '
                     'Central labels are generator diagnostics, not observables. A component missing from a bin has no MC statistics, not known zero rate. '
                     'Do not normalize veto-tagged counts as pure neutral-meson data.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mass_templates',type=Path)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    meta=json.loads((a.mass_templates/'mass_templates.json').read_text())
    outcome=templates(a.mass_templates/'candidate_templates.csv',meta['bdt_threshold'])
    outcome['denominators']=meta['denominators']
    a.out.write_text(json.dumps(outcome,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
