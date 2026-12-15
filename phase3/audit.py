"""Independent validation by enumerating all orders, then intersecting labels.

Bellman values use unnormalized probability mass and sum over children by
tensor contraction. No call to an optimization solver is needed for this audit.
"""
from itertools import permutations, combinations
import csv
import json
import numpy as np
from .bayes import Grid, MODELS, ROOT, panels


def leaves(x, worlds):
    n = len(x)
    orders = np.array(list(permutations(range(n))))
    rank = np.argsort(orders,axis=1)
    lo = np.column_stack([np.zeros(len(worlds),int),worlds])
    hi = lo+1
    hi[:,0] = 0
    # Construct earliest nondecreasing scores separately for each total order.
    valid = np.ones((len(worlds),len(orders)),bool)
    for j,t in enumerate(orders):
        valid[:,j] = (np.maximum.accumulate(lo[:,t],axis=1)<=hi[:,t]).all(axis=1)
    if not valid.any(axis=1).all():
        raise ValueError('no feasible order')
    loss = np.stack([sum(rank[:,u]>rank[:,v] for u,v in combinations(a,2))
                     for a in np.argsort(x,axis=0).T],axis=1)
    beaten = valid.astype(int) @ (loss > loss.min(axis=1,keepdims=True)).astype(int)
    labels = (beaten==0) @ (1 << np.arange(x.shape[1]))
    # Empty winner set gives a distinct admissible decision, impossibility.
    return np.where(labels,labels,1<<x.shape[1])


def reduce_axes(tensor, s, op):
    dims = tuple(v for k in s for v in (2**k, 8//2**k))
    return op.reduce(tensor.reshape(dims),axis=tuple(range(1,len(dims),2)))


def all_stops(grid, labels):
    stop = {}
    for s in grid.levels:
        mask = reduce_axes(labels,s,np.bitwise_and)
        stop[s] = mask!=0
        if not np.array_equal(stop[s].ravel()[grid.groups[s]],grid.stop[s]):
            raise ValueError(('stop',s))
    return stop


def value(stop, p, fee):
    prices = (0,1,3,9)
    values = {}
    for s in sorted(stop,key=sum,reverse=True):
        weight = reduce_axes(p,s,np.add)
        v = np.full(weight.shape,np.inf)
        for i,k in enumerate(s):
            for r in range(k+1,4):
                t = s[:i]+(r,)+s[i+1:]
                dims = weight.shape[:i+1]+(2**(r-k),)+weight.shape[i+1:]
                action = values[t].reshape(dims).sum(axis=i+1)
                v = np.minimum(v,action+(prices[r]-prices[k]+fee)*weight)
        values[s] = np.where(stop[s],0.,v)
    return values[(0,)*len(s)].item()+9+fee


def main():
    with (ROOT/'bounds.csv').open() as stream:
        targets = {(int(r['panel']),int(r['fee']),r['truth']):float(r['bayes'])
                   for r in csv.DictReader(stream)}
    games = json.loads((ROOT/'game.json').read_text())
    errors = []
    sums = [[],[]]
    checked = worlds = 0
    for number,x in panels():
        grid = Grid(x)
        labels = leaves(x,grid.worlds)
        stop = all_stops(grid,labels)
        worlds += len(labels)
        checked += sum(t.size for t in stop.values())
        for k,game in enumerate(games):
            fee = game['fee']
            for name,p in grid.laws.items():
                errors.append(abs(value(stop,p,fee)-targets[number,fee,name]))
            y = np.array(game['adversary'])
            p = y @ np.stack(list(grid.laws.values()))
            sums[k].append(value(stop,p,fee)-y@game['matched'])
    with (ROOT/'responses.csv').open() as stream:
        responses = list(csv.DictReader(stream))
    for k,game in enumerate(games):
        report = game['steps'][-1]
        upper = np.zeros(3)
        for part in game['support']:
            subset = [[float(r[n]) for n in MODELS] for r in responses
                      if int(r['fee'])==game['fee'] and int(r['index'])==part['index']]
            if len(subset)!=32:
                raise ValueError('incomplete strategy')
            upper += part['weight']*np.mean(subset,axis=0)
        errors.extend([abs(np.mean(sums[k])-report['lower']),
                       abs(max(upper-game['matched'])-report['upper'])])
    if max(errors)>1e-8 or checked!=32*15**4:
        raise ValueError('failed consistency')
    report = dict(states=checked,worlds=worlds,orders_per_world=120,
                  matched_values=len(targets),max_error=max(errors))
    print(report)
    (ROOT/'audit.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
