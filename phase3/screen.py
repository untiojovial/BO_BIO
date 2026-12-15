"""Post hoc constructive certificates on dense panels, independent of DP limits.

Use only sufficient conditions. A failure to construct a proof is unknown.
"""
from itertools import combinations
import csv
import json
import time
from .bench import ROOT
from .paths import Search


def ranks(a):
    return {u:i for i,u in enumerate(a)}


def edges(a,b):
    pos = ranks(b)
    return [(u,v) for u,v in combinations(a,2) if pos[u]>pos[v]]


def counter(a,b,required):
    # Priority topological order: pick the earliest currently available
    # vertex of b. A strict majority against a is a verifiable witness.
    preds = {v:set() for v in a}
    for u,v in required:
        preds[v].add(u)
    left = set(a)
    order = []
    while left:
        u = next(u for u in b if u in left and not (preds[u]&left))
        order.append(u)
        left.remove(u)
    pos = ranks(order)
    pairs = edges(a,b)
    if 2*sum(pos[u]<pos[v] for u,v in pairs) < len(pairs):
        return order
    return None


def loses(a,menu,lo,hi,future):
    w = [0]+[1]*(len(a)-1)
    for j,b in enumerate(menu):
        if b==a:
            continue
        if future:
            req = [(u,v) for u,v in edges(a,b) if lo[u]+w[u] < hi[v]-w[v]]
        else:
            req = [(u,v) for u,v in combinations(a,2) if hi[u]<lo[v]]
            req += [(v,u) for u,v in combinations(a,2) if hi[v]<lo[u]]
        t = counter(a,b,req)
        if t is not None:
            return j,t
    return None


def enough(a,menu,lo,hi):
    for b in menu:
        discord = edges(a,b)
        if 2*sum(hi[u]<lo[v] for u,v in discord) < len(discord):
            return False
    return True


def screen(menu,lo,hi):
    current = []
    for i,a in enumerate(menu):
        if enough(a,menu,lo,hi) and all(current):
            return dict(result=i,witness=current)
        current.append(loses(a,menu,lo,hi,False))
    if not all(current):
        return None
    future = [loses(a,menu,lo,hi,True) for a in menu]
    if all(future):
        return dict(result=-1,witness=future)
    for i,a in enumerate(menu):
        if future[i]:
            continue
        pos = ranks(a)
        for left,right in [(min(lo),max(hi)-1),(-4,3),(-8,7),(-2,2)]:
            z = [0]+[min(hi[u]-1,max(lo[u],round(left+(right-left)*pos[u]/(len(a)-1))))
                      for u in range(1,len(a))]
            h = [0]+[k+1 for k in z[1:]]
            if enough(a,menu,z,h):
                return dict(result=-2,witness=current,method=i,z=z)
    return None


def verify(proof,menu,lo,hi):
    # Replay stored permutations rather than trust the greedy procedure.
    r = proof['result']
    n = len(lo)
    if r not in (-2,-1,*range(len(menu))):
        raise ValueError('bad decision')
    if len(proof['witness'])!=(len(menu) if r<0 else r):
        raise ValueError('incomplete proof')
    for i,(j,t) in enumerate(proof['witness']):
        if sorted(t)!=list(range(n)):
            raise ValueError('invalid order')
        a,b = menu[i],menu[j]
        if len(edges(a,t))<=len(edges(b,t)):
            raise ValueError('no violation')
        if r==-1:
            pos = ranks(t)
            if any(pos[u]>pos[v] and lo[u]+(u!=0)<hi[v]-(v!=0) for u,v in edges(a,b)):
                raise ValueError('not universal')
        else:
            x = min(lo)
            for v in t:
                x = max(x,lo[v])
                if x>hi[v]:
                    raise ValueError('bad adversary')
    if r==-2:
        z = proof['z']
        if len(z)!=n or z[0]!=0 or any(not lo[v]<=z[v]<hi[v] for v in range(1,n)):
            raise ValueError('invalid refinement')
        lo,hi,r = z,[0]+[k+1 for k in z[1:]],proof['method']
    if r>=0 and not Search(menu,lo,hi,states=0).current(r):
        raise ValueError('insufficient evidence')


def main():
    with (ROOT/'bench.csv').open() as f:
        base = list(csv.DictReader(f))
    with (ROOT/'instances.jsonl').open() as f:
        items = list(map(json.loads,f))
    with (ROOT/'screen.jsonl').open('w') as out:
        for case, row in zip(items,base,strict=True):
            args = case['orders'],case['lo'],case['hi']
            begin = time.process_time_ns()
            result = screen(*args)
            elapsed = time.process_time_ns()-begin
            if result:
                verify(result,*args)
                if row['path'] not in ('states','nodes') and int(row['path'])!=result['result']:
                    raise ValueError((row,result))
            record = dict(n=case['n'],kind=case['kind'],rep=case['rep'],cpu_ns=elapsed,proof=result)
            print(json.dumps(record,separators=(',',':')),file=out)


if __name__=='__main__':
    main()
