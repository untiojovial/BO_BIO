"""Exploratory, after opening labels. Exhaustive certificate cost frontier."""
import csv,json,itertools
import numpy as np
from .policy import Panel,Oracle,INF
from .analysis import R,save
from .reference import external


def minimal(counts):
    # Costs are linear in the three counts reaching each rung and increments.
    return sorted(t for t in counts if not any(
        c!=t and all(a<=b for a,b in zip(c,t)) for c in counts))


def main():
    data=external()
    with (R/'hindsight.csv').open() as f:oracle={r['name']:int(r['minimum']) for r in csv.DictReader(f)}
    with (R/'panels.csv').open() as f:
        control={r['name']:float(r['mean_cost']) for r in csv.DictReader(f)
                 if r['case']=='0' and r['source']=='external' and r['policy']=='shuffle'}
    frontier=[]
    totals={(0,0,0)}
    for name,(X,y) in data.items():
        p=Panel(X);o=Oracle(y);o.buy(0,3)
        grids=[[(-INF,INF)]+[o.buy(i,k)[:2] for k in (1,2,3)] for i in range(1,len(X))]
        sufficient={}
        for levels in itertools.product(range(4),repeat=len(grids)):
            lo,hi=zip((0,0),*(g[k] for g,k in zip(grids,levels)))
            if p.s.status(lo,hi,-1)==-2:continue
            cnt=tuple(1+sum(k>=j for k in levels) for j in (1,2,3))
            sufficient.setdefault(cnt,'3'+''.join(map(str,levels)))
        keep=minimal(sufficient)
        if min(a+2*b+6*c for a,b,c in keep)!=oracle[name]:raise ValueError(name)
        for a,b,c in keep:
            frontier.append(dict(name=name,first=a,second=b,third=c,levels=sufficient[a,b,c]))
        totals=minimal({tuple(i+j for i,j in zip(u,v)) for u in totals for v in keep})
    save('frontier.csv',frontier)
    names=sorted(oracle)
    opt=np.array([oracle[k] for k in names])
    baseline=np.array([control[k] for k in names])
    indices=np.random.default_rng(20261214).integers(len(names),size=(10000,len(names)))
    ceiling=1-opt[indices].sum(axis=1)/baseline[indices].sum(axis=1)
    report=dict(total_vectors=32*4**7,aggregate_frontier=totals,shuffle_total=float(baseline.sum()),
                oracle_total=int(opt.sum()),ceiling_pct=100*(1-opt.sum()/baseline.sum()),
                upper_bound_on_lower_percentile=100*np.quantile(ceiling,.05))
    print(report)
    (R/'ceiling.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
