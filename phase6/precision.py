"""Full-data joint perturbations of cheap scores and reference plus timing sensitivity."""
from itertools import permutations,combinations
import argparse
from pathlib import Path
import numpy as np
from .analysis import ROOT,read,save,records,centers,FACTOR
import json

W = list(permutations(range(5)))
SIGNS = np.array([[w.index(u)>w.index(v) for u,v in combinations(range(5),2)] for w in W])
LOSS = (SIGNS[:,None,:]!=SIGNS[None,:,:]).sum(axis=2)


def possible(scores,width):
    return [i for i,w in enumerate(W) if all(scores[u]-scores[v]<=width for u,v in combinations(w,2))]


def joint(x,y,epsilon):
    # For each reference permutation the candidate may take its largest loss
    # and a distinct rival its smallest. Their uncertainty boxes are independent.
    reference = possible(y,100000)
    sets = [possible(col,2*epsilon) for col in np.array(x).T]
    lo = np.array([LOSS[np.ix_(reference,q)].min(axis=1) for q in sets])
    hi = np.array([LOSS[np.ix_(reference,q)].max(axis=1) for q in sets])
    regret = [max(0,int((hi[m]-np.delete(lo,m,axis=0).min(axis=0)).max())) for m in range(3)]
    return dict(variable=int(any(len(s)>1 for s in sets)),reference_orders=len(reference),
                worst_best=min(regret),**{f'loss{j}':v for j,v in enumerate(regret)})


def compute(out,data):
    results = []
    for source,i,a in records():
        y = centers(a)
        cases = [(source,a['x'],y)]
        if source=='acyclic':
            extra = json.loads((data/'live'/f'pair_{i:03}.jsonl').read_text().splitlines()[-1])
            z = list(y)
            s, = extra['steps']
            z[s['i']] = round(s['energy']*FACTOR*1e6)
            cases.append(('alternative',extra['x'],z))
        for name,x,v in cases:
            for eps in (1e-6,.01,.05):
                results.append(dict(source=name,id=i,epsilon=eps,**joint(x,v,eps)))
    save(out/'precision.csv',results)
    for name in ('acyclic','alternative','timed','development'):
        for eps in (1e-6,.01,.05):
            part = [r for r in results if r['source']==name and r['epsilon']==eps]
            print(name,eps,sum(a['variable'] for a in part),*[sum(a['worst_best']<=k for a in part) for k in (0,1)])
    rows = read(out/'pairs.csv')
    groups = sorted({a['graph'] for a in rows})
    values = np.array([[sum(float(r[f]) for r in rows if r['graph']==g)
                        for f in ('full_cpu','gp_cpu')] for g in groups])
    full,gp = values.sum(axis=0)
    rng = np.random.default_rng(60199)
    reps = values[rng.integers(len(groups),size=(20000,len(groups)))].sum(axis=1)
    ci = np.quantile(1-reps[:,1]/reps[:,0],[.025,.975])
    loo = 1-(gp-values[:,1])/(full-values[:,0])
    summary = dict(full=full,gp=gp,saving=1-gp/full,lo=ci[0],hi=ci[1],
                   omit_min=loo.min(),omit_max=loo.max())
    print(summary)
    save(out/'cpu.csv',[summary])


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT)
    parser.add_argument('--data',type=Path,default=ROOT)
    args = parser.parse_args()
    compute(args.out,args.data)
