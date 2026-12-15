"""Cross-check new cost, alternative-geometry and graph sensitivity analyses."""
import argparse
import json
from pathlib import Path
from statistics import mean
import numpy as np
from phase5.cohort import read,save
from phase5.inputs import indices
from .analysis import ROOT,IDS,records,centers,ITEMS,FACTOR
from .verify import incompatible,direct,require


def mask(x,y,r,k):
    return sum(1<<j for j in range(3) if direct(incompatible(x,j,k),dict(enumerate(y)))>=r)


def calculate(data=ROOT,out=ROOT):
    runs = {int(a['id']):a for a in read(out/'traces.csv') if a['source']=='acyclic'
            and a['arm']=='gp' and a['k']=='0' and a['r']=='50000'}
    panels = {int(a['id']):a for a in read(out/'panels.csv') if a['source']=='acyclic'
              and a['k']=='0' and a['r']=='50000'}
    base = {i:a for source,i,a in records() if source=='acyclic'}
    pairs,alt = [],[]
    for idx,i in enumerate(np.random.default_rng(60171).permutation(IDS).tolist()):
        first,second,extra = [json.loads(v) for v in (data/'live'/f'pair_{i:03}.jsonl').read_text().splitlines()]
        require(first['arm']==('full' if idx%2==0 else 'gp'),'treatment order')
        full,gp = sorted((first,second),key=lambda a:a['arm'])
        require([a['arm'] for a in (full,gp,extra)]==['full','gp','extra'],'pair')
        for a in (full,gp,extra):
            require('error' not in a and a['id']==i and all(s['gap']>0 for s in a['steps']),'failed pair')
        a = base[i]
        y = centers(a)
        require(centers(full)==y,'new full reference differs')
        for row in (gp,full):
            np.testing.assert_array_equal(a['x'],row['x'])
        require(''.join(str(s['i']) for s in gp['steps'])==runs[i]['path'],'GP path')
        require(gp['choice']==int(runs[i]['choice']),'GP choice')
        for step in gp['steps']:
            require(round(step['energy']*FACTOR*1e6)==y[step['i']],'changed purchase')
        exact = mask(a['x'],y,50000,0)
        require(exact==int(panels[i]['mask']),'mask')
        for arm in (full,gp):
            z = arm['choice']
            require(z==-1 if not exact else z>=0 and (exact>>z)&1,'unsafe')
        pairs.append(dict(id=i,graph=a['graph'],basis=a['basis'],first=first['arm'],
                          calls=len(gp['steps']),decision=gp['choice'],cap=panels[i]['cap'],
                          full_cpu=full['total']['cpu'],gp_cpu=gp['total']['cpu'],
                          full_wall=full['total']['wall'],gp_wall=gp['total']['wall'],
                          full_setup=full['setup']['cpu'],gp_setup=gp['setup']['cpu']))
        changed, = extra['steps']
        j = changed['i']
        require(indices(i)[j]==6 and extra['slot']==4,'torsion substitution')
        z = list(y)
        z[j] = round(changed['energy']*FACTOR*1e6)
        for k in (0,1):
            alt.append(dict(id=i,graph=a['graph'],k=k,old=mask(a['x'],y,50000,k),
                            new=mask(extra['x'],z,50000,k),old_tie=int(len(set(y))<5),
                            new_tie=int(len(set(z))<5)))
    save(out/'pairs.csv',pairs)
    save(out/'alternative.csv',alt)
    aggregated = []
    for group in sorted({p['graph'] for p in pairs}):
        rows = [p for p in pairs if p['graph']==group]
        aggregated.append(dict(graph=group,n=len(rows),coverage=mean(a['decision']!=-1 for a in rows),
                               calls=mean(a['calls'] for a in rows)))
    save(out/'graphs.csv',aggregated)
    print('graph coverage, calls',mean(a['coverage'] for a in aggregated),mean(a['calls'] for a in aggregated))
    for name in ('cpu','wall','setup'):
        f,g = [sum(a[p+'_'+name] for a in pairs) for p in ('full','gp')]
        print(name,f,g,1-g/f)
    for k in (0,1):
        block = [a for a in alt if a['k']==k]
        print(k,'old, new, both, old ties, new ties',*[sum(bool(a[field]) for a in block) for field in ('old','new')],
              sum(bool(a['old'] and a['new']) for a in block),*[sum(a[k] for a in block) for k in ('old_tie','new_tie')])


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT)
    parser.add_argument('--data',type=Path,default=ROOT)
    args = parser.parse_args()
    calculate(args.data,args.out)
