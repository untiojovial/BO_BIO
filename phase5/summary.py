"""Paired percentile summaries. One cluster per generic heavy-atom 2-core."""
import numpy as np
from .cohort import OUT,read,save

FIELDS = ['full','degree','uniform','gp','robust','minimum']


def summarize(n,name,rows,families):
    groups = sorted({r['family'] for r in rows})
    count = len(groups)
    values = []
    for group in groups:
        subset = [r for r in rows if r['family']==group]
        v = np.array([[int(r[k]) for k in FIELDS] for r in subset]).mean(axis=0)
        values.append(v)
        families.append(dict(n=n,cohort=name,family=group,panels=len(subset),**dict(zip(FIELDS,v))))
    full,degree,uniform,gp,robust,minimum = np.array(values).T
    data = dict(saving=1-gp/n,degree_gain=degree-gp,uniform_gain=uniform-gp,robust_gain=robust-gp,
                excess=gp-minimum)
    idx = np.random.default_rng(50311).integers(count,size=(20000,count))
    failures = sum(bool(r['errors']) for r in rows)
    for metric,x in data.items():
        mean = x.mean()
        lo,low,hi = np.quantile(x[idx].mean(axis=1),[.025,.05,.975])
        loo = (x.sum()-x)/(count-1) if count>1 else [np.nan]
        yield dict(n=n,cohort=name,panels=len(rows),families=count,failures=failures,
                   metric=metric,mean=mean,lo=lo,q05=low,hi=hi,omit_min=min(loo),omit_max=max(loo),
                   success=int(not failures and low>.20)
                   if (n,name,metric)==(5,'strict','saving') else '')


def main():
    rows = read(OUT/'traces.csv')
    summary,families = [],[]
    for n in (5,7):
        complete = [r for r in rows if int(r['n'])==n]
        if len(complete)!=259 or len({r['id'] for r in complete})!=259:
            raise ValueError('coverage')
        for name,part in [('strict',[r for r in complete if r['old']=='0']),
                          ('familiar',[r for r in complete if r['old']=='1']),('all',complete)]:
            for tag,group in [('',part),('_agree',[r for r in part if r['unanimous']=='1']),
                              ('_disagree',[r for r in part if r['unanimous']=='0']),
                              ('_no_cheap_ties',[r for r in part if r['cheap_tie']=='0'])]:
                if group:
                    summary.extend(summarize(n,name+tag,group,families))
    save(OUT/'summary.csv',summary)
    save(OUT/'families.csv',families)
    for r in summary:
        if '_' not in r['cohort'] or r['metric']=='saving' and not r['cohort'].endswith('agree'):
            print(r['n'],r['cohort'],r['panels'],r['families'],r['metric'],
                  *(round(r[k],5) for k in ('mean','lo','q05','hi','omit_min','omit_max')))


if __name__=='__main__':
    main()
