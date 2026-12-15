"""Panel-first analysis with matched resampling. All reported costs are simulated."""
import csv,gzip,json
from collections import defaultdict
import numpy as np
from .policy import POLICIES,STOCHASTIC,CASES
from .external import HERE

R=HERE/'results'


def save(name,rows):
    with (R/name).open('w') as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def load(name):
    data=defaultdict(list)
    with gzip.open(R/(name+'.jsonl.gz'),'rt') as f:
        for line in f:
            r=json.loads(line)
            case=CASES.index((tuple(r['prices']),r['credit']))
            data[case,r['name'],r['policy']].append((r['cost'],r['decision'],len(r['steps']),r['ess']))
    return data


def main():
    summary=[]; details=[]; effects=[]
    with (R/'hindsight.csv').open() as f:
        opt={r['name']:(int(r['minimum']),int(r['minimum_direct'])) for r in csv.DictReader(f)}
    for source in ['external','dev']:
        data=load(source)
        if source=='external':
            for (j,name,p),rows in load('draw64').items():data[j,name,'gp64']=rows
        names=sorted({n for _,n,_ in data})
        n=len(names)
        if n!=(32 if source=='external' else 627):raise ValueError(n)
        boot=np.random.default_rng(20261214).integers(n,size=(10000,n))
        for case in range(4 if source=='external' else 1):
            full=CASES[case][0][-1]*(8 if source=='external' else 10)
            methods=POLICIES+(('gp64',) if source=='external' and not case else ())
            arrays={}
            for kind in methods:
                blocks=[data[case,name,kind] for name in names]
                if not all(len(x)==(20 if kind in STOCHASTIC+('gp64',) else 1) for x in blocks):
                    raise ValueError(kind)
                costs=np.array([[r[0] for r in rows] for rows in blocks])
                neg=np.array([[r[1]<0 for r in rows] for rows in blocks])
                if np.any(neg!=neg[:,:1]):raise ValueError('inconsistent endpoint')
                ar=arrays[kind]=costs.mean(axis=1)
                ess=[e for rows in blocks for r in rows for e in r[3]]
                summary.append(dict(source=source,case=case,policy=kind,panels=n,negative=int(neg[:,0].sum()),
                    mean_cost=round(ar.mean(),6),mean_purchases=round(np.mean([r[2] for rows in blocks for r in rows]),5),
                    full_price=full,save_full_pct=round(100*(1-ar.mean()/full),4),
                    no_negative_mean=round(np.where(neg,full,costs).mean(),5) if case==0 else '',
                    median_ess=round(float(np.median(ess)),3) if ess else ''))
                for name,r,c in zip(names,blocks,ar):
                    details.append(dict(source=source,case=case,name=name,policy=kind,mean_cost=c,
                                        impossible=int(r[0][1]<0)))
                if source=='external' and case==0:
                    minimum=np.array([opt[n][int(kind=='direct')] for n in names])
                    if np.any(costs<minimum[:,None]):raise ValueError('oracle violated')
                    if kind=='gp':
                        print('Optimal traces',np.sum(costs==minimum[:,None]),costs.size,
                              'oracle totals',np.array(list(opt.values())).sum(axis=0))
            gp=arrays['gp']
            sample_gp=gp[boot].sum(axis=1)
            for k,control in arrays.items():
                if k=='gp':continue
                estimates=100*(1-sample_gp/control[boot].sum(axis=1))
                lo,one,hi=np.quantile(estimates,[.025,.05,.975])
                effects.append(dict(source=source,case=case,control=k,
                    gp_saving_pct=round(100*(1-gp.sum()/control.sum()),5),lo95=round(lo,5),
                    hi95=round(hi,5),lower_one_sided=round(one,5),
                    wins=int((gp<control).sum()),ties=int((gp==control).sum()),losses=int((gp>control).sum())))
    save('summary.csv',summary);save('paired.csv',effects);save('panels.csv',details)


if __name__=='__main__':main()
