"""Reproduce the 40-panel audit from local electronic structure and GP records."""
import argparse
import csv
from pathlib import Path
import json
from itertools import groupby
import numpy as np
from phase4.chem import FACTOR,key
from phase5.cohort import save,read
from .radius import ITEMS,SUBSETS,INF,rankings,compile_rules,all_limits,verdict
from .planner import ARMS,Policies,samples
from .reference import ROOT,IDS

BASE = Path(__file__).resolve().parents[1]
RADII = (0,10000,25000,50000,100000,200000,500000)


def records():
    for source,ids,template in [
            ('acyclic',IDS,'phase6/results/reference/panel_{:03}.json'),
            ('timed',[int(r['id']) for r in read(BASE/'phase5/results/timing_set.csv')],
             'phase5/results/physical/time_{:03}.jsonl'),
            ('development',range(20),'phase4/results/live/panel_{:02}.jsonl')]:
        for i in ids:
            lines = (BASE/template.format(i)).read_text().splitlines()
            block = [json.loads(row) for row in lines]
            a, = [r for r in block if r.get('arm','full')=='full']
            if a.get('panel',a.get('id'))!=i or 'error' in a:
                raise ValueError(f'panel failure retained in raw results: {source}, {i}')
            if ([s['i'] for s in a['steps']]!=list(ITEMS)
                    or any(s['gap']<=0 for s in a['steps'])):
                raise ValueError('incomplete calculation')
            yield source,i,a


def generate():
    from phase2.policy import Panel
    priors = {}
    for source,i,a in records():
        p = Panel(np.array(a['x']))
        priors[f'{source}/{i}'] = dict(mu=p.mu.tolist(),cov=p.C.tolist(),seed=key(60000+i))
    (ROOT/'priors.json').write_text(json.dumps(priors,indent=2,allow_nan=False)+'\n')


def centers(a):
    return tuple(round(s['energy']*FACTOR*1e6) for s in a['steps'])


def experiment(out):
    priors = json.loads((ROOT/'priors.json').read_text())
    panels,decisions,details,energies = [],[],[],[]
    for source,i,a in records():
        x,y = np.array(a['x']),centers(a)
        info = dict(source=source,id=i)
        for j,s in enumerate(a['steps']):
            energies.append(dict(**info,item=j,hartree=s['energy'],micro_kcal=y[j],gfn2=x[j,0],
                                 gfn1=x[j,1],mmff=x[j,2]))
        p = priors[f'{source}/{i}']
        policies = Policies(x,samples(**p),p['seed'])
        for slack in (0,1):
            rules = compile_rules(rankings(x),slack)
            limits = all_limits(rules,y)
            for s,row in limits.items():
                details.append(dict(**info,k=slack,subset=''.join(map(str,s)),
                                    **{f'{name}{m}':v for m,pair in enumerate(row)
                                       for name,v in zip(('g','p'),pair)}))
            full = limits[ITEMS]
            if any(g!=p for g,p in full):
                raise ValueError('complete threshold mismatch')
            for radius in RADII:
                eligible = [s for s in SUBSETS if verdict(limits[s],radius) is not None]
                winners = sum(1<<j for j,(g,_) in enumerate(full) if g>=radius)
                instance = dict(**info,k=slack,r=radius)
                panels.append(dict(**instance,mask=winners,cap=max(g for g,_ in full),
                                   floor=len(eligible[0]),witness=''.join(map(str,eligible[0])),
                                   certificates=sum(len(s)==len(eligible[0]) for s in eligible)))
                for arm in ARMS:
                    d = policies.replay(arm,rules,radius,y.__getitem__)
                    z = d['choice']
                    if not ((z==-1 and not winners) or (z>=0 and winners&(1<<z))):
                        raise ArithmeticError('unsafe decision')
                    if len(eligible[0])>d['calls']:
                        raise ArithmeticError('floor violation')
                    decisions.append(dict(**instance,arm=arm,**d))
        print(source,i,flush=True)
    for name,rows in [('panels',panels),('traces',decisions),('thresholds',details),('energies',energies)]:
        save(out/(name+'.csv'),rows)
    summary = []
    for source in ('acyclic','timed','development'):
        for k in (0,1):
            for r in RADII:
                def match(z):
                    return z['source']==source and z['k']==k and z['r']==r
                subset = list(filter(match,panels))
                runs = list(filter(match,decisions))
                summary.append(dict(source=source,k=k,r=r,n=len(subset),covered=sum(bool(z['mask']) for z in subset),
                                    unique=sum(z['mask'].bit_count()==1 for z in subset),
                                    floor=sum(z['floor'] for z in subset),full=5*len(subset),
                                    **{arm:sum(d['calls'] for d in runs if d['arm']==arm) for arm in ARMS}))
    save(out/'summary.csv',summary)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generate-priors',action='store_true')
    parser.add_argument('--out',type=Path,default=ROOT)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    if args.generate_priors:
        generate()
    experiment(args.out)
