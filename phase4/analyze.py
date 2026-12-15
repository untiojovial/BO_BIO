"""Paired first experiment, reverse repeat and disclosed post hoc diagnostics."""
from collections import defaultdict
from statistics import median, mean
import json
import numpy as np
from .audit import ROOT, ARMS, load, audit, require, write, key

NBOOT = 10000
FACTOR = 627.5094740631


def times(r):
    d = {'queries':len(r['steps'])}
    for name in ('cpu','wall'):
        d[name] = r['total'][name]
    for phase in ('geometry','predictors','planning'):
        d[phase] = r[phase]['cpu']
    for phase in ('rhf','mp2','selection'):
        d[phase] = sum(s[phase]['cpu'] for s in r['steps'])
    d['selection'] += r['last_check']['cpu']
    return d


def comparison(treatment,control):
    a,b = map(np.array,(treatment,control))
    sample = np.random.default_rng(43218).integers(len(a),size=(NBOOT,len(a)))
    ab,bb = a[sample].sum(axis=1),b[sample].sum(axis=1)
    require((bb>0).all(),'zero denominator')
    low,high = np.quantile(100*(1-ab/bb),[.025,.975])
    return dict(saving=100*(1-a.sum()/b.sum()),lo95=low,hi95=high,
                wins=int((a<b).sum()),ties=int((a==b).sum()),losses=int((a>b).sum()))


def stages(data):
    summary = []
    for j,group in data.items():
        row = group['staged']
        histories = list(row['sensors'].values())
        n = len(histories)
        skipped = len(row['audit_only'])
        widths = [(max(h['history'][0])-min(h['history'][0]))*FACTOR for h in histories]
        summary.append(dict(panel=j,smiles=row['smiles'],queries=n,possible=2*n,skipped=skipped,
                            cpu=row['total']['cpu'],wall=row['total']['wall'],
                            rhf=sum(h['rhf']['cpu'] for h in histories),
                            transform=sum(h['transform']['cpu'] for h in histories),
                            coarse=sum(h['coarse']['cpu'] for h in histories),
                            initial_width_sum=sum(widths),
                            timed_refine=sum(s['timing']['cpu'] for s in row['steps'] if s['action']=='refine'),
                            audit_cpu=sum(s['timing']['cpu'] for s in row['audit_only'])))
    write(ROOT/'stages.csv',summary)
    return {k:sum(r[k] for r in summary) for k in summary[0] if k not in ('panel','smiles')}


def main():
    live = load()
    repeat = load(with_staged=False,folder='repeat')
    minima,report = audit(live)
    m2,rep = audit(repeat)
    require(all((a['minimum'],a['mask'],a['method'])==(b['minimum'],b['mask'],b['method'])
                for a,b in zip(minima,m2,strict=True)),'different certificates')
    prices = defaultdict(list)
    for j in live:
        for arm in ARMS:
            first,second = live[j][arm],repeat[j][arm]
            require(first['digest']==second['digest'],'design drift')
            require(first['decision']==second['decision'],'decision drift')
            require([s['i'] for s in first['steps']]==[s['i'] for s in second['steps']],'trajectory drift')
            for a,b in zip(first['steps'],second['steps']):
                require(key(a['energy'],a['i'])==key(b['energy'],b['i']),'repeat energy')
                for row in (a,b):
                    prices[j,row['i']].append(row['rhf']['cpu']+row['mp2']['cpu'])
    require(len(prices)==100,'missing prices')
    write(ROOT/'prices.csv',[dict(panel=j,i=i,n=len(t),median_cpu=median(t),min_cpu=min(t),max_cpu=max(t))
                            for (j,i),t in sorted(prices.items())])
    rows = []
    for j in live:
        for arm in ARMS:
            raw = []
            for label,group in [('first',live),('repeat',repeat)]:
                r = group[j][arm]
                d = times(r)
                d['shared'] = d['cpu']-d['rhf']-d['mp2']+sum(median(prices[j,t['i']]) for t in r['steps'])
                raw.append(d)
                rows.append(dict(panel=j,arm=arm,run=label,**d))
            rows.append(dict(panel=j,arm=arm,run='mean',**{k:mean([a[k] for a in raw]) for k in raw[0]}))
        minima[j].update(upper=live[j]['robust']['game']['upper'],lower=live[j]['robust']['game']['lower'],
                         paths_identical=int(len({tuple(v['i'] for v in live[j][a]['steps'])
                                             for a in ('uniform','robust','gp')})==1))
    write(ROOT/'minima.csv',minima)
    write(ROOT/'panels.csv',rows)
    summary,contrasts = [],[]
    for subset in ('all','disagree'):
        for run in ('first','repeat','mean'):
            by_arm = {arm:[r for r in rows if r['run']==run and r['arm']==arm and
                           (subset=='all' or not minima[r['panel']]['unanimous'])] for arm in ARMS}
            for arm,block in by_arm.items():
                summary.append(dict(subset=subset,run=run,arm=arm,n=len(block),
                                    **{k:sum(r[k] for r in block) for k in raw[0]}))
                if arm=='robust':
                    continue
                for measure in ('cpu','wall','queries','shared'):
                    result = comparison([r[measure] for r in by_arm['robust']],[r[measure] for r in block])
                    contrasts.append(dict(subset=subset,run=run,control=arm,metric=measure,**result))
    write(ROOT/'summary.csv',summary)
    write(ROOT/'contrasts.csv',contrasts)
    report.update(repeat=rep,stage_totals=stages(live),
                  zero_game=sum(abs(r['upper'])<1e-8 for r in minima),
                  identical_paths=sum(r['paths_identical'] for r in minima),
                  worst_lp_gap=max(r['upper']-r['lower'] for r in minima),
                  direct_calls=sum(len(t) for t in prices.values()))
    (ROOT/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
    for row in contrasts:
        if row['subset']=='all' and row['metric']=='cpu':
            print(row)


if __name__=='__main__':
    main()
