#!/usr/bin/env python3
"""Hemisphere-balance and signed-thrust angle checks on independent charged templates."""

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import hashlib

import numpy as np
from sklearn.metrics import roc_auc_score

from charged_mass_templates import MASS_EDGES
from central_loose_report import count, inputs
from kinematics import corrected_mass, massless_solutions
from signal_reco_benchmark import fit_observables


def four(row, obj):
    en, eta, phi = (float(row[f'{obj}_{k}']) for k in ('e','eta','phi'))
    pt = float(row['lepton_p'])/math.cosh(eta) if obj=='lepton' else float(row['photon_pt'])
    return np.asarray((en,pt*math.cos(phi),pt*math.sin(phi),pt*math.sinh(eta)))


def measure(rows, path, truth):
    with inputs(path) as get:
        m=json.loads(get('manifest.json'))
        source=Path(m['input']['path']).name
        beam=float(m['configuration']['sqrt_s'])/2
        events={count(r['event_entry']):r for r in csv.DictReader(get('events.csv').splitlines())}
        pending={(count(r['event_entry']),count(r['candidate_slot'])):r for r in rows}
        selected=[]
        for r in csv.DictReader(get('candidates.csv').splitlines()):
            key=count(r['event_entry']),count(r['candidate_slot'])
            if key in pending:
                selected.append((pending.pop(key),r))
    if pending:
        raise ValueError(f'{path}: missing candidate rows')
    for meta,r in selected:
        ev=count(r['event_entry']); event=events[ev]
        axis=np.asarray([float(event[f'thrust_{k}']) for k in 'xyz'])
        axis *= (1 if count(r['hemi']) else -1)/np.linalg.norm(axis)
        p_miss=np.asarray([float(event[f'p{k}_miss']) for k in 'xyz'])
        e_miss=float(event['e_miss'])
        lepton, photon=four(r,'lepton'),four(r,'photon')
        vis=lepton+photon
        sig=int(float(r['hemi']))
        e_sig,e_opp=(float(event[f'e_hemi{i}']) for i in (sig,1-sig))
        d_sig,d_opp=beam-e_sig,beam-e_opp
        if not np.isclose(d_sig,float(r['e_miss_hemi']),atol=2.e-5,rtol=0) or not np.isclose(d_sig+d_opp,e_miss,atol=2.e-5,rtol=0):
            raise ValueError(f'{source}:{ev}: hemisphere energies do not close')
        if not np.isclose(corrected_mass(vis,axis),float(r['m_corr']),atol=.003,rtol=0):
            raise ValueError(f'{source}:{ev}: corrected mass does not close')
        closure=p_miss+vis[1:]
        transverse=np.linalg.norm(closure-np.dot(closure,axis)*axis)
        p_miss2=float(np.dot(p_miss,p_miss))
        out=dict(component=meta['component'], channel=meta['channel'], bdt_score=float(meta['bdt_score']),
                 visible_share=float(vis[0]/e_sig), extra_visible_gev=float(e_sig-vis[0]),
                 signal_energy_deficit_gev=d_sig,
                 opp_energy_deficit_gev=d_opp, single_invisible_energy_residual_gev=e_miss-float(np.linalg.norm(p_miss)),
                 global_missing_mass2_gev2=e_miss**2-p_miss2,
                 hemi_missing_mass2_gev2=d_sig**2-p_miss2,
                 transverse_balance_gev=float(transverse), cos_helicity=None, root_delta_p_gev=None,
                 true_axis_mcorr=None, truth_cos_helicity=None, thrust_error_deg=None, true_axis_has_root=None,
                 mcorr=float(r['m_corr']))
        # Keep entire central files in one fold. Forced validation events are independent
        # and neither forced file was used to train or calibrate the frozen BDT.
        split_key = source if meta['component']=='central' else f'{source}:{ev}'
        out['fold'] = int.from_bytes(hashlib.blake2b(split_key.encode(),digest_size=4,person=b'hemi-fit').digest(),'big')%5
        roots=massless_solutions(vis,axis,float(m['configuration']['m_b']))
        if roots:
            # Rank by the signal hemisphere energy only; do not use the opposite-side residual to pick a root.
            root=min(roots,key=lambda p:abs(p[0]-vis[0]-d_sig))
            obs=fit_observables(lepton,photon,root)
            out['cos_helicity']=obs['cos_helicity'] if obs else None
            out['root_delta_p_gev']=float(np.linalg.norm(p_miss-(np.asarray(root[1:])-vis[1:])))
        if meta['component']=='signal_fiducial_direct':
            b=truth[source,ev]
            direction=np.asarray([float(b[f'b_p{k}']) for k in 'xyz'])
            out['true_axis_mcorr']=corrected_mass(vis,direction)
            out['true_axis_has_root']=bool(massless_solutions(vis,direction,float(m['configuration']['m_b'])))
            out['truth_cos_helicity']=float(b['cos_theta_l'])
            out['thrust_error_deg']=float(np.degrees(np.arccos(np.clip(np.dot(direction,axis)/np.linalg.norm(direction),-1,1))))
        yield out


def summarise(rows):
    def stats(k):
        values=[r[k] for r in rows if r[k] is not None]
        return dict(n=len(values),quantiles_16_50_84=np.percentile(values,[16,50,84]).tolist() if values else None)
    fields=('visible_share','extra_visible_gev','opp_energy_deficit_gev','single_invisible_energy_residual_gev',
            'transverse_balance_gev','root_delta_p_gev','mcorr','true_axis_mcorr','thrust_error_deg',
            'global_missing_mass2_gev2','hemi_missing_mass2_gev2')
    cut={k:sum(test(r) for r in rows) for k,test in {
         'visible_share_gt_0p5':lambda r:r['visible_share']>.5,
         'visible_share_gt_0p8':lambda r:r['visible_share']>.8,
         'abs_opp_energy_deficit_lt_5':lambda r:abs(r['opp_energy_deficit_gev'])<5.,
         'abs_single_invisible_energy_residual_lt_2':lambda r:abs(r['single_invisible_energy_residual_gev'])<2.,
         'transverse_balance_lt_2':lambda r:r['transverse_balance_gev']<2.,
         'abs_global_missing_mass2_lt_10':lambda r:abs(r['global_missing_mass2_gev2'])<10.,
         'abs_hemi_missing_mass2_lt_10':lambda r:abs(r['hemi_missing_mass2_gev2'])<10.,
         'positive_energy_abs_hemi_missing_mass2_lt_10':lambda r:(r['signal_energy_deficit_gev']>0 and abs(r['hemi_missing_mass2_gev2'])<10.),
         'energy_share_and_opp_balance':lambda r:r['visible_share']>.8 and abs(r['opp_energy_deficit_gev'])<5.,
    }.items()}
    edges=(-1.,-.5,0.,.5,1.)
    angles=[r['cos_helicity'] for r in rows if r['cos_helicity'] is not None]
    angle_pairs=[(r['truth_cos_helicity'],r['cos_helicity']) for r in rows if r['truth_cos_helicity'] is not None and r['cos_helicity'] is not None]
    truth_angles=[r['truth_cos_helicity'] for r in rows if r['truth_cos_helicity'] is not None]
    mat=np.histogram2d(*zip(*angle_pairs),bins=(edges,edges))[0].astype(int) if angle_pairs else np.zeros((4,4),int)
    no_angle=np.histogram(truth_angles,bins=edges)[0]-mat.sum(axis=1)
    mass_edges=(-np.inf,-400.,-100.,-25.,-10.,0.,10.,25.,100.,400.,np.inf)
    mm=dict(edges_gev2=['-inf' if x==-np.inf else 'inf' if x==np.inf else x for x in mass_edges],
            **{k:np.histogram([r[f'{k}_missing_mass2_gev2'] for r in rows],bins=mass_edges)[0].tolist()
               for k in ('global','hemi')})
    corr=[r['mcorr'] for r in rows]
    mm['mcorr_edges_gev']=[float(e) if np.isfinite(e) else 'inf' for e in MASS_EDGES]
    mm['mcorr_vs_hemi'] = np.histogram2d(corr,[r['hemi_missing_mass2_gev2'] for r in rows],
                                         bins=(MASS_EDGES,mass_edges))[0].astype(int).tolist()
    if sum(mm['global'])!=len(rows) or sum(mm['hemi'])!=len(rows) or sum(map(sum,mm['mcorr_vs_hemi']))!=len(rows):
        raise ValueError('missing-mass histograms do not close')
    return dict(events=len(rows),statistics={k:stats(k) for k in fields},cut_counts=cut,missing_mass2=mm,
                angular=dict(edges=edges,valid=len(angles),reconstructed=np.histogram(angles,bins=edges)[0].tolist(),
                             truth_to_reco=mat.tolist(),selected_but_no_angle_by_truth_bin=no_angle.tolist(),
                             axis_with_truth_direction_roots=sum(r['true_axis_has_root'] is True for r in rows)))


def joint_discrimination(signal, background):
    """Held-out diagnostic of incremental shape information, not a sensitivity fit."""
    rows = signal+background
    y = np.arange(len(rows)) < len(signal)
    fold = np.array([r['fold'] for r in rows])
    axes = {'mcorr':(0.,3.,4.5,5.3,7.,np.inf), 'bdt_score':(0.,.5,.9,.97,1.),
            'hemi_missing_mass2_gev2':(-np.inf,-50.,-10.,10.,50.,np.inf),
            'visible_share':(0.,.4,.6,.8,np.inf)}
    indices = {k:np.searchsorted(edges,[r[k] for r in rows],side='right').clip(1,len(edges)-1)-1
               for k,edges in axes.items()}
    result = {}
    for name,extra in (('mass_score',()),('plus_missing_mass2',('hemi_missing_mass2_gev2',)),
                       ('plus_energy_share',('visible_share',))):
        keys=('mcorr','bdt_score')+extra
        dims=tuple(len(axes[k])-1 for k in keys)
        cell=np.ravel_multi_index(tuple(indices[k] for k in keys),dims)
        auc=[]
        for f in range(5):
            test=fold==f
            p=np.bincount(cell[~test & y],minlength=math.prod(dims))+.5
            q=np.bincount(cell[~test & ~y],minlength=math.prod(dims))+.5
            score=(p/p.sum())/(q/q.sum())
            auc.append(float(roc_auc_score(y[test],score[cell[test]])))
        result[name]=dict(auc_by_fold=auc,mean_auc=float(np.mean(auc)))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=Path,required=True)
    p.add_argument('--archive-root',type=Path,required=True)
    p.add_argument('--templates',type=Path,required=True)
    p.add_argument('--signal',type=Path,nargs=2,required=True)
    p.add_argument('--truth',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    meta=json.loads((a.templates/'mass_templates.json').read_text())
    jobs=[json.loads(line) for line in a.jobs.read_text().splitlines()]
    paths={Path(j['meta']['source']).name:a.archive_root/j['dest_subdir']/'central_loose.tar.gz' for j in jobs}
    for path in a.signal:
        m=json.loads((path/'manifest.json').read_text()); paths[Path(m['input']['path']).name]=path
    truth={}
    with a.truth.open() as f:
        for r in csv.DictReader(f): truth[Path(r['input_file']).name,count(r['event_entry'])]=r
    sources=defaultdict(list)
    with (a.templates/'candidate_templates.csv').open() as f:
        for r in csv.DictReader(f):
            if count(r['pass_neutral_veto_500']) and r['component'] in ('central','signal_fiducial_direct'):
                sources[r['input_file']].append(r)
    groups=defaultdict(list)
    for name,rows in sources.items():
        for r in measure(rows,paths[name],truth): groups[f"{r['component']}_{r['channel']}"].append(r)
    out={}
    for key,rows in groups.items():
        tight=[r for r in rows if r['bdt_score']>=meta['bdt_threshold']]
        if (len(rows),len(tight)) != tuple(meta['templates'][key][k]['events'] for k in ('veto500','tight_bdt_veto500')):
            raise ValueError(f'{key}: fails the frozen selection-count check')
        out[key]={'veto500':summarise(rows),'tight_bdt_veto500':summarise(tight)}
    out['heldout_discrimination']={ch:joint_discrimination(groups[f'signal_fiducial_direct_{ch}'],groups[f'central_{ch}'])
                                   for ch in ('e','mu')}
    out['note']='Fixed BDT candidate and veto; no extra cuts. Missing mass squared is signed: global uses (sqrt(s)-E_vis)^2-|p_miss|^2; hemisphere proxy uses (sqrt(s)/2-E_vis,signal)^2-|p_miss|^2, inferring signal momentum from the visible opposite recoil. No neutrino mass constraint enters either. Angle uses the constrained root closest to the signal energy deficit. True axis is diagnostic, not a detector scenario. Angular matrix is conditional on correct selected signal; also needs fiducial losses and background response in a fit.'
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
