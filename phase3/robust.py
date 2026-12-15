"""Post hoc minimax-regret game over three laws. Full-tree best responses."""
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from scipy.optimize import linprog
from .bayes import Grid, MODELS, ROOT, panels, PRICE, save


def game(matrix):
    """Restricted minimizing mixture and maximizing law from the LP dual."""
    n,m = matrix.shape
    result = linprog([0.]*n+[1.], A_ub=np.c_[matrix.T,-np.ones(m)], b_ub=np.zeros(m),
                     A_eq=[np.r_[np.ones(n),0]], b_eq=[1.], bounds=[(0,None)]*n+[(None,None)])
    if not result.success:
        raise RuntimeError(result.message)
    x = result.x[:n].clip(0)
    y = (-result.ineqlin.marginals).clip(0)
    x, y = x/x.sum(), y/y.sum()
    if abs((x@matrix).max()-(matrix@y).min())>1e-7:
        raise ValueError('duality gap')
    return x,y


def best(g, fee, mixture):
    laws = np.stack(list(g.laws.values()))
    prior = np.array(mixture) @ laws
    costs = g.costs(fee)
    vals, act = {}, {}
    for s in g.levels:
        if not g.choices[s]:
            vals[s] = np.zeros(g.size)
            continue
        code = g.groups[s]
        mass = np.bincount(code,prior)
        q = np.stack([c+np.bincount(code,prior*vals[t])/mass
                      for c,(_,_,t) in zip(costs[s],g.choices[s])])
        low = q.min(axis=0)
        act[s] = (q<=low+1e-11).argmax(axis=0)[code][None,:]
        vals[s] = np.where(g.stop[s],0.,low[code])
    spent,_ = g.evaluate(costs,act,fee)
    expectation = laws@spent[0]
    value = vals[g.start][0]+PRICE[3]+fee
    if abs(mixture@expectation-value)>1e-8:
        raise ArithmeticError('bad best response')
    return expectation,value


@lru_cache(None)
def chunk(i):
    return [(j,Grid(x)) for j,x in panels() if j%3==i]


def response(i,fee,mix):
    return [(j,*best(g,fee,mix)) for j,g in chunk(i)]


def run(pools,fee):
    policies, costs, detail, steps = [], [], [], []

    def add(mix):
        fs = [pool.submit(response,i,fee,mix) for i,pool in enumerate(pools)]
        data = sorted(r for f in fs for r in f.result())
        for j,e,_ in data:
            detail.append(dict(fee=fee,index=len(policies),panel=j,**dict(zip(MODELS,e))))
        policies.append(mix.tolist())
        costs.append(np.mean([e for _,e,_ in data],axis=0))
        return np.mean([v for _,_,v in data])

    reference = np.array([add(p) for p in np.eye(3)])
    for it in range(40):
        matrix = np.array(costs)-reference
        x,y = game(matrix)
        upper = (x@matrix).max()
        lower = add(y)-y@reference
        gap = upper-lower
        steps.append(dict(iteration=it,upper=upper,lower=lower,gap=gap))
        print(fee,it,round(lower,6),round(upper,6),flush=True)
        if gap < -1e-8:
            raise ArithmeticError('invalid game bounds')
        if gap <= .005:
            report = dict(fee=fee,models=MODELS,matched=reference.tolist(),steps=steps,
                          support=[dict(weight=w,index=i,prior=policies[i]) for i,w in enumerate(x) if w>0],
                          adversary=y.tolist(),priors=policies,costs=(x@np.array(costs[:-1])).tolist(),
                          regrets=(x@matrix).tolist())
            return report,detail
    raise ArithmeticError('gap not closed')


def main():
    pools = [ProcessPoolExecutor(1) for _ in range(3)]
    try:
        reports,detail = zip(*(run(pools,fee) for fee in (0,2)))
    finally:
        for p in pools:
            p.shutdown()
    save('responses.csv',[r for block in detail for r in block])
    (ROOT/'game.json').write_text(json.dumps(reports,indent=2)+'\n')


if __name__ == '__main__':
    main()
