"""Verify paired computations, prices, stability and cross-reference agreement."""
import argparse
from pathlib import Path
import numpy as np
from phase4 import audit as independent
from phase4.sensitivity import tolerance
from .cohort import OUT,read,save
from .plans import features,menu


def verify(path=OUT/'physical'):
    rows = []
    data = features()
    traces = {int(r['id']):r for r in read(OUT/'traces.csv') if r['n']=='5'}
    setup = {int(r['id']):int(r['nao']) for r in read(OUT/'timing_set.csv')}
    order = np.random.default_rng(50278).permutation(list(setup))
    for j,i in enumerate(order):
        arms = independent.read(path/f'time_{i:03}.jsonl')
        expected = ['full','gp'] if j%2==0 else ['gp','full']
        independent.require([a['arm'] for a in arms]==expected,'order')
        full,gp = sorted(arms,key=lambda a:a['arm'])
        out = dict(id=i,nao=setup[i],first=expected[0],full_cpu='',gp_cpu='',full_wall='',gp_wall='',
                   calls='',decision='',published_optimal='',same_choice='',stable='',max_delta='',error='')
        if any('error' in a for a in arms):
            out['error'] = str([a.get('error') for a in arms])
            rows.append(out)
            continue
        ref = {s['i']:s['energy'] for s in full['steps']}
        independent.require(len(ref)==len(full['steps'])==5,'full panel')
        delta = []
        for a in arms:
            independent.require(a['id']==i and all(s['nao']==setup[i] for s in a['steps']),'identity')
            np.testing.assert_allclose(a['x'],menu(data[i],5),atol=1e-8,rtol=0)
            table = independent.answers(a['x'])
            independent.require(table==independent.answers(full['x']),'rank repeatability')
            delta.append(independent.primary(a,table,ref))
            for resource in ('cpu','wall'):
                out[a['arm']+'_'+resource] = a['total'][resource]
        decision = gp['decision']
        out.update(calls=len(gp['steps']),decision=decision,max_delta=max(delta),
                   published_optimal=int(bool(int(traces[i]['winners']) & (1<<decision))),
                   same_choice=int(decision==int(traces[i]['gp_choice'])),
                   stable=int(decision in tolerance(table,ref,.10)))
        rows.append(out)
    return rows


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=OUT/'physical')
    args = p.parse_args()
    rows = verify(args.source)
    target = args.source.parent/'timing.csv'
    save(target,rows)
    failures = [r for r in rows if r['error']]
    print('failures',failures)
    if not failures:
        for k in ('cpu','wall'):
            full,gp = [sum(r[a+'_'+k] for r in rows) for a in ('full','gp')]
            print(k,full,gp,1-gp/full)
        print({k:sum(r[k] for r in rows) for k in ('calls','published_optimal','same_choice','stable')})
