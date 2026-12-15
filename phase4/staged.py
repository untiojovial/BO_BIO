"""Secondary, online hybrid study with genuinely deferred pair terms."""
import argparse
from itertools import permutations,combinations
import json
from pathlib import Path
import numpy as np
from .chem import SMILES
from .interval import Deferred
from .run import clock,elapsed,setup,ROOT


def compatible(order,boxes):
    # Conservative tie treatment at the rounded numerical resolution.
    low = -np.inf
    for i in order:
        l,h = boxes[i]
        low = max(low,round(l*1e7))
        if low>round(h*1e7):
            return False
    return True


def admissible(order,boxes):
    return compatible([i for i in order if i in boxes],boxes)


def labels(x):
    methods = np.argsort(x,axis=0,kind='stable').T
    table = {}
    for t in permutations(range(len(x))):
        losses = [sum(t.index(u)>t.index(v) for u,v in combinations(a,2)) for a in methods]
        table[t] = {i for i,v in enumerate(losses) if v==min(losses)}
    return table


def next_step(tree,policy,table,boxes,done):
    valid = [t for t in table if admissible(t,boxes)]
    if not valid:
        raise ArithmeticError('inconsistent boxes')
    common = set.intersection(*(table[t] for t in valid))
    if common:
        return 'stop',min(common)
    m = sum(1<<i for i in boxes)
    choices = set()
    for t in valid:
        observed = tuple(i for i in t if i in boxes)
        k = tree.keys[m][observed]
        choices.add(None if tree.stop[m][k]>=0 else int(policy[m][k]))
    if len(choices)==1 and None not in choices:
        return 'new',choices.pop()
    free = set(boxes)-done
    if free:
        return 'refine',max(sorted(free),key=lambda i:boxes[i][1]-boxes[i][0])
    # When exact rounded keys tie, revert to the protocol index rule.
    verdict,i = tree.choose({j:r[0] for j,r in boxes.items()},policy)
    return ('stop',verdict) if verdict>=0 else ('new',i)


def execute(j):
    start = clock()
    numbers,xyz,tree,plan,record = setup(j,'robust')
    table = labels(np.asarray(record['x']))
    sensors,steps = {},[]
    while True:
        boxes = {i:s.last for i,s in sensors.items()}
        done = {i for i,s in sensors.items() if not s.missing}
        kind,i = next_step(tree,plan,table,boxes,done)
        if kind=='stop':
            break
        t = clock()
        if kind=='new':
            if i in sensors:
                raise ValueError('duplicate')
            sensors[i] = Deferred(numbers,xyz[i])
        else:
            sensors[i].refine()
        steps.append(dict(action=kind,i=i,interval=sensors[i].last,timing=elapsed(t)))
    record.update(arm='staged',decision=i,steps=steps,total=elapsed(start))
    # Only after timed inference, complete every purchased cell for validation.
    extra = []
    for k,s in sensors.items():
        while s.missing:
            t = clock()
            s.refine()
            extra.append(dict(i=k,timing=elapsed(t)))
    record['audit_only'] = extra
    record['sensors'] = {k:dict(history=s.history,rhf=s.rhf,transform=s.transform,coarse=s.coarse)
                         for k,s in sensors.items()}
    return record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT/'staged.jsonl')
    args = parser.parse_args()
    with args.out.open('x') as f:
        for j in np.random.default_rng(48191).permutation(len(SMILES)).tolist():
            r = execute(j)
            print(json.dumps(r,allow_nan=False,separators=(',',':')),file=f,flush=True)
            print(j,len(r['sensors']),len(r['audit_only']),round(r['total']['cpu'],3),flush=True)


if __name__=='__main__':
    main()
