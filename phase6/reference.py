"""One complete timed reference pass on the previously excluded acyclic stratum."""
import argparse
from multiprocessing import Pool
from pathlib import Path
import json
import os
from pyscf import gto
from phase4.chem import orbitals,total,predictors
from phase4.run import clock,elapsed
from phase5.inputs import geometry,indices
from phase5.cohort import OUT,read,mol,blocks

ROOT = Path(__file__).parent/'results'
IDS = (34,134,441,497,76,105,130,456,363,374,77,152)


def selection():
    rows = []
    for r in read(OUT/'cohort.csv'):
        if r['status']=='acyclic':
            i = int(r['id'])
            count = sum((2*s[0]+1)*(len(s[1])-1) for a in mol(i,0).GetAtoms()
                        for s in gto.basis.load('cc-pvdz',a.GetSymbol()))
            rows.append((count,i,r['graph']))
    result = sorted(rows)[:12]
    if tuple(i for _,i,_ in result)!=IDS:
        raise ValueError('cohort mismatch')
    return result


def work(task):
    path,(basis,i,graph) = task
    out = dict(id=i,graph=graph,basis=basis,slots=indices(i)[:5],steps=[])
    start = clock()
    try:
        z,xyz,ms = geometry(i,5)
        x = predictors(z,xyz,ms)
        out.update(numbers=z.tolist(),xyz=xyz.tolist(),x=x.tolist(),setup=elapsed(start))
        for j,pos in enumerate(xyz):
            t = clock()
            p,hf,info = orbitals(z,pos)
            e = total(p,hf)
            del p
            if info['nao']!=basis:
                raise ValueError('basis mismatch')
            out['steps'].append(dict(i=j,hf=hf,energy=e,time=elapsed(t),**info))
    except Exception as exc:
        out['error'] = repr(exc)
    out['total'] = elapsed(start)
    with (path/f'panel_{i:03}.json').open('x') as stream:
        print(json.dumps(out,allow_nan=False),file=stream)
    print(i,len(out['steps']),out.get('error',''),flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT/'reference')
    args = parser.parse_args()
    if any(os.getenv(k)!='1' for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')):
        raise RuntimeError('use one thread per process')
    blocks()
    jobs = selection()
    args.out.mkdir(exist_ok=False,parents=True)
    with Pool(3) as pool:
        pool.map(work,[(args.out,r) for r in reversed(jobs)],chunksize=1)
