"""Find price-dependent certificate optima, replay with the independent solver."""
import json
from itertools import product
import numpy as np
from .bayes import Grid, panels, ROOT
from .paths import Search


def counts(s):
    return tuple(1+sum(k >= r for k in s) for r in (1,2,3))


def witnesses(x, z):
    orders = np.argsort(x,axis=0).T.tolist()
    feasible = {}
    for s in product(range(4),repeat=4):
        widths = [2**(3-k) for k in s]
        low = [0]+[(v+4)//w*w-4 for v,w in zip(z,widths)]
        high = [0]+[l+w for l,w in zip(low[1:],widths)]
        result = Search(orders,low,high).classify()
        if result != -2:
            feasible.setdefault(counts(s),[s,result])
    return [dict(counts=a, levels=(3,)+s, decision=d) for a,(s,d) in feasible.items()
            if not any(a!=b and all(u<=v for u,v in zip(b,a)) for b in feasible)]


def main():
    out = []
    total = 0
    for j,x in panels():
        g = Grid(x)
        cnt = np.array([counts(s) for s in g.levels])
        ok = np.stack([g.stop[s] for s in g.levels])
        ideal = np.stack([np.where(ok,c[:,None],99).min(axis=0) for c in cnt.T])
        multiple = ~np.any(ok & (cnt.sum(axis=1)[:,None] == ideal.sum(axis=0)),axis=0)
        total += int(multiple.sum())
        if multiple.any() and len(out)<5:
            k = np.flatnonzero(multiple)[0]
            z = g.worlds[k].tolist()
            front = witnesses(x,z)
            if len(front)<2:
                raise ValueError('cross-check')
            out.append(dict(panel=j,orders=np.argsort(x,axis=0).T.tolist(),z=[0]+z,front=front))
    result = dict(worlds=32*4096,non_singleton=total,examples=out)
    print(total,out[:1])
    (ROOT/'frontier.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
