"""Run pre-specified comparisons with a separate acquisition interface."""
from .policy import POLICIES,STOCHASTIC,CASES,Panel,play,Oracle,library
from .data import dev
from .external import HERE
import hashlib,gzip,json,time,argparse
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
import numpy as np


def dataset(source):
    if source=='dev':return dev()
    from .reference import external
    return external()


def experiment(task):
    name,(X,y),source,policies,seeds,draws,cases,cap=task
    p=Panel(X)
    xhash=hashlib.sha256(np.asarray(X,dtype='<f8').tobytes()).hexdigest()
    rows=[]
    for prices,credit in cases:
        for kind in policies:
            for seed in range(seeds if kind in STOCHASTIC else 1):
                key=int.from_bytes(hashlib.sha256(f'v2/{name}/{seed}'.encode()).digest()[:8],'big')
                o=Oracle(y,prices,credit)
                steps,d,ess=play(p,o.buy,kind,key,prices,credit,draws,cap)
                rows.append(dict(source=source,name=name,policy=kind,seed=seed,prices=prices,
                                 credit=credit,draws=draws,limit=cap,xhash=xhash,
                                 steps=steps,cost=o.total,decision=d,ess=ess))
    return rows


def run(source,output,limit=None,workers=4,seeds=20,draws=16,policies=POLICIES,
        sensitivity=False,proof_limit=256):
    panels=dataset(source)
    if not panels or seeds<1 or draws<1:raise ValueError('empty experiment')
    cases=CASES if sensitivity else CASES[:1]
    tasks=[(name,entry,source,policies,seeds,draws,cases,proof_limit)
           for name,entry in list(panels.items())[:limit]]
    library()
    path=Path(output)
    path.parent.mkdir(parents=True,exist_ok=True)
    costs,totals=Counter(),Counter()
    tick=time.monotonic()
    with Pool(workers) as pool,path.open('xb') as f,gzip.GzipFile(
            filename='',fileobj=f,mode='wb',mtime=0,compresslevel=6) as out:
        for i,block in enumerate(pool.imap(experiment,tasks),1):
            for row in block:
                key=(row['prices'],row['credit'],row['policy'])
                costs[key]+=row['cost']
                totals[key]+=1
                out.write((json.dumps(row,separators=(',',':'),allow_nan=False)+'\n').encode())
            if i%50==0:print(i,len(tasks),round(time.monotonic()-tick,2),flush=True)
    print('seconds',round(time.monotonic()-tick,3),'runs',sum(totals.values()))
    for key in totals:print(key,totals[key],round(costs[key]/totals[key],4))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',choices=['dev','external'],default='dev')
    parser.add_argument('--output',required=True)
    parser.add_argument('--limit',type=int)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--seeds',type=int,default=20)
    parser.add_argument('--draws',type=int,default=16)
    parser.add_argument('--proof-limit',type=int,default=256)
    parser.add_argument('--policies',nargs='+',choices=POLICIES,default=POLICIES)
    parser.add_argument('--sensitivity',action='store_true')
    run(**vars(parser.parse_args()))
