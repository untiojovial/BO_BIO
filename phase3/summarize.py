"""Generate table sources directly from the stored records."""
import csv
import json
from pathlib import Path
from statistics import mean, median
from .bayes import ROOT, MODELS, save

PAPER = Path(__file__).parent/'paper'


def rows(name):
    with (ROOT/(name+'.csv')).open() as stream:
        return list(csv.DictReader(stream))


def main():
    records = rows('policies')
    games = json.loads((ROOT/'game.json').read_text())
    methods = list(dict.fromkeys(r['policy'] for r in records))
    if len(records)!=2112 or len(methods)!=11:
        raise ValueError('policy table')
    table = []
    for m in methods:
        for fee in (0,2):
            for law in MODELS:
                sample = [r for r in records if int(r['fee'])==fee and r['truth']==law and r['policy']==m]
                if sorted(int(r['panel']) for r in sample)!=list(range(32)):
                    raise ValueError('panels')
                table.append(dict(policy=m,fee=fee,truth=law,**{k:mean(float(r[k]) for r in sample)
                                  for k in ('cost','queries','regret')}))
    save('means.csv',table)
    end = chr(92)*2+'\n'
    labels = ['GP, one step','GP, two steps','GP, optimal','Symmetric, one step',
              'Symmetric, two steps','Symmetric, optimal','Uniform, one step',
              'Uniform, two steps','Uniform, optimal','Degree','Rounds']
    with (PAPER/'policy_rows.tex').open('w') as f:
        for m,label in zip(methods,labels,strict=True):
            f.write(label+' & '+' & '.join(f"{r['cost']:.3f}" for r in table if r['policy']==m)+end)
        f.write('Minimax mixture & '+' & '.join(f'{a:.3f}' for g in games for a in g['costs'])+end)
    b = rows('bench')
    with (ROOT/'screen.jsonl').open() as f:
        checks = list(map(json.loads,f))
    for r,c in zip(b,checks,strict=True):
        if (int(r['n']),r['kind'],int(r['rep'])) != (c['n'],c['kind'],c['rep']):
            raise ValueError('misaligned screen')
        r['resolved'] = int(r['path'] not in ('states','nodes'))
        r['combined'] = max(r['resolved'],int(bool(c['proof'])))
    report = []
    with (PAPER/'scale_rows.tex').open('w') as f:
        for n in sorted({int(r['n']) for r in b}):
            block = []
            for kind in ('sparse','blocks','dense'):
                sub = [r for r in b if r['kind']==kind and int(r['n'])==n]
                block.append(dict(n=n,kind=kind,total=len(sub),base=sum(r['resolved'] for r in sub),
                                  combined=sum(r['combined'] for r in sub),
                                  median_ms=median(int(r['cpu_ns']) for r in sub)/1e6,
                                  peak_kib=max(int(r['peak_bytes']) for r in sub)/1024))
            report.extend(block)
            dense = block[-1]
            f.write(' & '.join([str(n)]+[f"{r['median_ms']:.2f}" for r in block]+[
                str(dense['base']),str(dense['combined']),f"{dense['peak_kib']/1024:.2f}"])+end)
    save('scale.csv',report)
    print('Resolved',sum(r['resolved'] for r in b),sum(r['combined'] for r in b))
    print('Independent candidate checks',sum(int(r['checked_candidates']) for r in b))


if __name__=='__main__':
    main()
