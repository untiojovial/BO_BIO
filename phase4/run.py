"""Warm software, no caching across arms. Serial runs inside each panel."""
from pathlib import Path
from multiprocessing import Pool
import argparse
import hashlib
import json
import time
import os
import numpy as np
from .chem import SMILES, geometries, predictors, orbitals, total, key
from .order import ARMS, prepare

ROOT = Path(__file__).parent/'results'


def clock():
    return time.process_time_ns(), time.perf_counter_ns()


def elapsed(start):
    cpu,wall = clock()
    return dict(cpu=(cpu-start[0])/1e9,wall=(wall-start[1])/1e9)


def setup(j,arm):
    start = clock()
    numbers,xyz,ms,target,actual = geometries(j)
    geom = elapsed(start)
    t = clock()
    x = predictors(numbers,xyz,ms)
    pred = elapsed(t)
    t = clock()
    tree,plan,meta = prepare(x,key(j),arm)
    planning = elapsed(t)
    digest = hashlib.sha256(numbers.tobytes()+xyz.tobytes()+x.tobytes()).hexdigest()
    record = dict(panel=j,smiles=SMILES[j],arm=arm,target=target,angles=actual,
                  numbers=numbers.tolist(),xyz=xyz.tolist(),x=x.tolist(),digest=digest,
                  geometry=geom,predictors=pred,planning=planning,game=meta)
    return numbers,xyz,tree,plan,record


def execute(j,arm):
    start = clock()
    numbers,xyz,tree,plan,record = setup(j,arm)
    energies,steps = {},[]
    while True:
        t = clock()
        decision,i = tree.choose(energies,plan)
        if arm=='full' and len(energies)<len(xyz):
            i = len(energies)
        selection = elapsed(t)
        if i is None:
            break
        t = clock()
        p,hf,details = orbitals(numbers,xyz[i])
        first = elapsed(t)
        u = clock()
        energies[i] = energy = total(p,hf)
        del p
        second = elapsed(u)
        steps.append(dict(i=i,selection=selection,rhf=first,mp2=second,
                          hf=hf,energy=energy,**details))
    record.update(steps=steps,decision=decision,last_check=selection,total=elapsed(start))
    return record


def schedule():
    rng = np.random.default_rng(42118)
    order = rng.permutation(len(SMILES))
    for block in range(0,len(order),5):
        arms = rng.permutation(ARMS).tolist()
        for k in range(5):
            yield int(order[block+k]),arms[k:]+arms[:k]


def bench(item):
    root,j,arms = item
    path = root/f'panel_{j:02}.jsonl'
    with path.open('x') as stream:
        for arm in arms:
            try:
                record = execute(j,arm)
            except Exception as error:
                print(json.dumps(dict(panel=j,arm=arm,error=repr(error))),file=stream,flush=True)
                raise
            print(json.dumps(record,separators=(',',':'),allow_nan=False),file=stream,flush=True)
            print(j,arm,len(record['steps']),round(record['total']['cpu'],3),flush=True)
    return j


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT/'live')
    parser.add_argument('--workers',type=int,default=3)
    args = parser.parse_args()
    if any(os.getenv(k)!='1' for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')):
        raise RuntimeError('set thread variables to 1')
    args.out.mkdir(parents=True,exist_ok=False)
    with Pool(args.workers) as pool:
        pool.map(bench,[(args.out,j,a) for j,a in schedule()],chunksize=1)


if __name__=='__main__':
    main()
