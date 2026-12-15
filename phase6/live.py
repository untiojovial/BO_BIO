"""Post hoc paired execution and independent additional torsion point."""
import json
import os
from multiprocessing import Pool
from pathlib import Path
import argparse
import numpy as np
from phase2.policy import Panel
from phase4.chem import orbitals,total,predictors,FACTOR,key
from phase4.run import clock,elapsed
from phase4.order import Tree
from phase5.inputs import geometry,indices
from phase5.cohort import blocks
from .reference import ROOT,IDS
from .radius import compile_rules,rankings,bounds,verdict,ITEMS
from .planner import samples,ordinal_prior


def singlepoint(z,pos,j):
    t = clock()
    p,hf,info = orbitals(z,pos)
    e = total(p,hf)
    del p
    return dict(i=j,energy=e,hf=hf,time=elapsed(t),**info)


def execute(i,arm):
    compile_rules.cache_clear()
    start = clock()
    z,xyz,ms = geometry(i,5)
    x = predictors(z,xyz,ms)
    rules = compile_rules(rankings(x),0)
    if arm=='gp':
        panel = Panel(x)
        tree = Tree(x)
        prior = ordinal_prior(samples(panel.mu,panel.C,key(60000+i)))
        plan = tree.solve(prior)[0]
    setup = elapsed(start)
    obs,steps = {},[]
    while True:
        answer = verdict(bounds(rules,obs),50000)
        if arm=='full' and len(obs)<5:
            j = len(obs)
        elif answer is not None:
            break
        else:
            mask = sum(1<<j for j in obs)
            order = tuple(sorted(obs,key=lambda j:(obs[j],j)))
            h = tree.keys[mask][order]
            if tree.stop[mask][h]<0:
                j = int(plan[mask][h])
            else:
                j = max((u for u in ITEMS if u not in obs),key=lambda u:tree.degree[u])
        step = singlepoint(z,xyz[j],j)
        steps.append(step)
        obs[j] = round(step['energy']*FACTOR*1e6)
    return dict(id=i,arm=arm,total=elapsed(start),setup=setup,x=x.tolist(),steps=steps,choice=answer)


def extra(i):
    z,xyz,ms = geometry(i,7)
    slots = indices(i)
    j = slots.index(6)
    alt = slots.index(4)
    subset = [alt if u==j else u for u in ITEMS]
    x = predictors(z,xyz[subset],[ms[u] for u in subset])
    return dict(id=i,arm='extra',x=x.tolist(),slot=slots[alt],xyz=xyz[alt].tolist(),
                steps=[singlepoint(z,xyz[alt],j)])


def worker(task):
    path,i,arms = task
    with (path/f'pair_{i:03}.jsonl').open('x') as stream:
        for arm in arms:
            try:
                row = execute(i,arm) if arm!='extra' else extra(i)
            except Exception as exc:
                row = dict(id=i,arm=arm,error=repr(exc))
            print(json.dumps(row,allow_nan=False),file=stream,flush=True)
            print(i,arm,len(row.get('steps',[])),row.get('error',''),flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT/'live')
    args = parser.parse_args()
    if any(os.getenv(k)!='1' for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')):
        raise RuntimeError('use one thread per process')
    blocks()
    Panel(np.zeros((5,3)))
    args.out.mkdir(exist_ok=False,parents=True)
    order = np.random.default_rng(60171).permutation(IDS).tolist()
    jobs = [(args.out,i,(['full','gp'] if j%2==0 else ['gp','full'])+['extra'])
            for j,i in enumerate(order)]
    with Pool(3) as pool:
        pool.map(worker,jobs,chunksize=1)
