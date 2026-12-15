"""Compile rank-only decisions for every history before opening the labels."""
from functools import lru_cache
from itertools import combinations, permutations
import json
import numpy as np
from phase2.policy import Panel
from phase3.robust import game
from phase4.chem import key
from .cohort import OUT, save
from .inputs import selected, indices

ARMS = ('degree','uniform','gp','robust')


@lru_cache(None)
class Lattice:
    def __init__(self,n):
        self.n = n
        h = [list(permutations(range(n),k)) for k in range(n+1)]
        self.lookup = [{v:j for j,v in enumerate(level)} for level in h]
        self.offset = np.cumsum([0]+list(map(len,h[:-1])))
        self.pos = np.argsort(h[-1],axis=1)
        self.actions,self.child = [],[]
        for k,level in enumerate(h[:-1]):
            choices = [[i for i in range(n) if i not in v] for v in level]
            self.actions.append(np.array(choices,dtype=np.uint8))
            self.child.append(np.array([
                [[self.lookup[k+1][v[:r]+(i,)+v[r:]] for r in range(k+1)]
                 for i in a] for v,a in zip(level,choices)],dtype=np.int32))

    def reduce(self,leaves,op):
        # Any one unused item partitions all completions by insertion rank.
        levels = [leaves]
        for a in reversed(self.child):
            levels.append(op.reduce(levels[-1][a[:,0]],axis=1))
        return levels[::-1]

    def masks(self,x):
        p = self.pos
        loss = np.stack([sum(p[:,i]>p[:,j] for i,j in combinations(m,2))
                         for m in np.argsort(x,axis=0,kind='stable').T],axis=1)
        opt = loss==loss.min(axis=1,keepdims=True)
        return self.reduce((opt@[1,2,4]).astype('uint8'),np.bitwise_and)


def laws(t,x,p,seed):
    noise = np.random.default_rng(seed).standard_normal((4096,t.n-1)) @ np.linalg.cholesky(p.C).T

    def law(center):
        sample = np.argsort(np.column_stack((np.zeros(len(noise)),noise+center)),axis=1,kind='stable')
        idx = t.lookup[-1]
        count = np.bincount([idx[tuple(row)] for row in sample],minlength=len(idx))+.5
        return count/count.sum()

    return np.stack((law(p.mu),np.full(len(t.pos),1/len(t.pos)),law(x[1:,0]-x[0,0])),axis=1)


class Problem:
    def __init__(self,x,seed):
        self.t = Lattice(len(x))
        self.legal = self.t.masks(x)
        panel = Panel(x)
        self.mass = self.t.reduce(laws(self.t,x,panel,seed),np.add)
        self.degree = [panel.degree[a].argmax(axis=1) for a in self.t.actions]

    def distribution(self,plan):
        # At a fixed policy, reachable histories partition the surviving worlds.
        active = np.array([0])
        counts = []
        for k,mask in enumerate(self.legal):
            stop = mask[active]!=0
            counts.append(self.mass[k][active[stop]].sum(axis=0))
            if k<self.t.n:
                a = active[~stop]
                active = self.t.child[k][a,plan[k][a]].ravel()
        dist = np.array(counts)
        np.testing.assert_allclose(dist.sum(axis=0),1,atol=1e-10)
        return dist

    def solve(self,mix):
        cost = np.zeros(len(self.t.pos))
        plan = []
        for k in reversed(range(self.t.n)):
            weight = self.mass[k]@mix
            q = cost[self.t.child[k]].sum(axis=2)+weight[:,None]
            best = q.min(axis=1)
            plan.append((q<=best[:,None]+1e-11*weight[:,None]).argmax(axis=1))
            cost = np.where(self.legal[k]!=0,0,best)
        plan.reverse()
        dist = self.distribution(plan)
        risk = np.arange(len(dist))@dist
        if abs(cost[0]-risk@mix)>1e-8:
            raise ArithmeticError('Bellman replay')
        return plan,risk,dist

    def compile(self,seed):
        responses = [self.solve(y) for y in np.eye(3)]
        opt = np.diag([r for _,r,_ in responses])
        for j in range(60):
            matrix = np.stack([r for _,r,_ in responses])-opt
            mix,y = game(matrix)
            upper = (mix@matrix).max()
            response = self.solve(y)
            lower = (response[1]-opt)@y
            if lower>upper+1e-8:
                raise ArithmeticError('invalid game bounds')
            if upper-lower<=.001:
                chosen = int(np.random.default_rng(seed+11).choice(len(mix),p=mix))
                plans = [self.degree]+[responses[k][0] for k in (1,0,chosen)]
                actions = np.stack([np.concatenate([a[np.arange(len(a)),b]
                                      for a,b in zip(self.t.actions,plan)]) for plan in plans])
                meta = dict(seed=seed,upper=upper,lower=lower,iteration=j,draw=chosen,
                            gp_on_gp=responses[0][1][0],gp_on_uniform=responses[0][1][1],
                            uniform_on_gp=responses[1][1][0],uniform_on_uniform=opt[1])
                return actions,np.concatenate(self.legal),meta,responses[0][2]
            responses.append(response)
        raise ArithmeticError('unresolved game')


def features():
    records = [json.loads(line) for line in (OUT/'features.jsonl').read_text().splitlines()]
    if [r['id'] for r in records]!=[int(r['id']) for r in selected()]:
        raise ValueError('coverage')
    return {r['id']:r for r in records}


def menu(record,n):
    if record['slots']!=indices(record['id']):
        raise ValueError('slot mismatch')
    x = np.asarray(record['x'])[:n]
    if x.shape!=(n,3) or not np.isfinite(x).all():
        raise ValueError('features')
    return x-np.median(x,axis=0)


def forecast(distributions):
    rows = [r for r in selected() if r['old_family']=='0']
    groups = np.array([r['family'] for r in rows])
    weights = np.array([groups==f for f in sorted(set(groups))],float)
    weights /= weights.sum(axis=1,keepdims=True)
    m = len(weights)
    rng = np.random.default_rng(50512)
    resample = rng.multinomial(m,np.ones(m)/m,size=2000)/m
    rows_out = []
    for j,name in enumerate(('gp','uniform')):
        samples = np.array([rng.choice(6,size=2000,p=distributions[int(r['id'])][:,j])
                            for r in rows])
        saving = 1-weights@samples/5
        lower = np.quantile(resample@saving,.05,axis=0)
        rows_out.append(dict(law=name,mean=saving.mean(),pass_rate=(lower>.20).mean(),
                             simulations=2000,bootstraps=2000,seed=50512))
    save(OUT/'forecast.csv',rows_out)


def main():
    items = features()
    rows = []
    for n in (5,7):
        plans,masks,dist = {},{},{}
        for i,record in items.items():
            seed = key(50000+i)
            try:
                plans[i],masks[i],meta,dist[i] = Problem(menu(record,n),seed).compile(seed)
            except Exception as exc:
                print('failure',n,i,repr(exc),flush=True)
                dist[i] = np.eye(n+1)[:,-1:,None].reshape(n+1,1).repeat(3,axis=1)
                continue
            rows.append(dict(id=i,n=n,**meta))
        np.savez_compressed(OUT/f'plans{n}.npz',ids=list(plans),actions=list(plans.values()),
                            legal=list(masks.values()))
        print(n,len(plans),flush=True)
        if n==5:
            forecast(dist)
    save(OUT/'planner.csv',rows)


if __name__=='__main__':
    main()
