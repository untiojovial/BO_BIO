"""Live reference sub-study. Reads only the structure blocks, never SD energies."""
from multiprocessing import Pool
import argparse
import json
import os
from pathlib import Path
import numpy as np
from phase4.chem import predictors, key, orbitals, total
from phase4.order import prepare
from phase4.run import clock,elapsed
from .inputs import geometry
from .cohort import OUT, read, blocks


def execute(i,arm):
    start = clock()
    z,xyz,ms = geometry(i,5)
    setup = elapsed(start)
    t = clock()
    x = predictors(z,xyz,ms)
    pred = elapsed(t)
    t = clock()
    tree,plan,_ = prepare(x,key(50000+i),arm)
    planning = elapsed(t)
    steps,obs = [],{}
    while True:
        result,j = tree.choose(obs,plan)
        if arm=='full' and len(obs)<5:
            j = len(obs)
        if j is None:
            break
        t = clock()
        p,hf,info = orbitals(z,xyz[j])
        rhf = elapsed(t)
        t = clock()
        obs[j] = total(p,hf)
        del p
        steps.append(dict(i=j,energy=obs[j],hf=hf,rhf=rhf,mp2=elapsed(t),**info))
    return dict(id=i,arm=arm,total=elapsed(start),geometry=setup,predictors=pred,planning=planning,
                x=x.tolist(),steps=steps,decision=result)


def worker(task):
    dest,i,arms = task
    blocks()
    with (dest/f'time_{i:03}.jsonl').open('x') as stream:
        for arm in arms:
            try:
                r = execute(i,arm)
            except Exception as exc:
                r = dict(id=i,arm=arm,error=repr(exc))
            print(json.dumps(r,allow_nan=False),file=stream,flush=True)
            print(i,arm,len(r.get('steps',[])),r.get('error',''),flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--out',type=Path,default=OUT/'physical')
    args = parser.parse_args()
    if any(os.getenv(k)!='1' for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']):
        raise RuntimeError('set thread variables to 1')
    args.out.mkdir(exist_ok=False,parents=True)
    ids = [int(r['id']) for r in read(OUT/'timing_set.csv')]
    order = np.random.default_rng(50278).permutation(ids).tolist()
    tasks = [(args.out,i,['full','gp'] if k%2==0 else ['gp','full']) for k,i in enumerate(order)]
    with Pool(args.workers) as pool:
        pool.map(worker,tasks,chunksize=1)


if __name__=='__main__':
    main()
