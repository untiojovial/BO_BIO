"""Empirical Bellman policies for capped energy separations. No reference argument."""
import numpy as np
from phase4.order import Tree
from .radius import N, ITEMS, PAIRS, SUBSETS, WORLDS, signature, bounds, verdict

ARMS = ('degree','uniform','gp','gap_gp','gap_shuffle')


def samples(mu,cov,seed,size=4096):
    noise = np.random.default_rng(seed).standard_normal((size,N-1)) @ np.linalg.cholesky(cov).T
    return np.column_stack((np.zeros(len(noise)),noise+mu))


def ordinal_prior(draws):
    hist = {p:.5 for p in WORLDS}
    for row in np.argsort(draws,axis=1,kind='stable'):
        hist[tuple(row)] += 1
    w = np.array(list(hist.values()))
    return w/w.sum()


def encode(values):
    code = 0
    for v in values:
        code = code*(2*N-1)+v+N-1
    return code


def codes(draws,radius):
    # Every pair observed together contributes one base-9 digit.
    centers = np.rint(draws*1_000_000).astype('int64')
    delta = {p:centers[:,p[1]]-centers[:,p[0]] for p in PAIRS}
    digit = {p:np.sign(d)*np.minimum(N-1,abs(d)//(2*radius+1)) for p,d in delta.items()}
    for subset in reversed(SUBSETS):
        key = np.zeros(len(draws),dtype='int64')
        for (u,v),d in digit.items():
            if u in subset and v in subset:
                key = key*(2*N-1)+d+N-1
        yield subset,key,centers


def done_vector(rules,s,y,r):
    """Vectorized equivalent of verdict for all prior samples."""
    good = np.zeros(len(y),bool)
    possible = np.zeros(len(y),bool)
    gap = 2*r+1
    for terms in rules:
        for edges,paths in terms:
            sure = np.ones(len(y),bool)
            for u,v in edges:
                if u not in s or v not in s:
                    sure[:] = False
                    break
                sure &= (y[:,v]-y[:,u]>=gap)
            viable = np.ones(len(y),bool)
            for u,v,d in paths:
                if u in s and v in s:
                    viable &= (y[:,v]-y[:,u]>=gap*d)
            good |= sure
            possible |= viable
    return good | ~possible


class GapPlan:
    def __init__(self,rules,draws,radius):
        self.radius = radius
        self.actions = {}
        remaining = {}
        for subset,key,y in codes(draws,radius):
            if subset==ITEMS:
                remaining[subset] = np.zeros(len(draws),int)
                continue
            ids,groups = np.unique(key,return_inverse=True)
            stop = done_vector(rules,subset,y,radius)
            choices = [i for i in ITEMS if i not in subset]
            q = np.stack([remaining[tuple(sorted((*subset,i)))] for i in choices])
            expected = np.stack([np.bincount(groups,row) for row in q])
            best = expected.argmin(axis=0)
            self.actions[subset] = dict(zip(ids,np.asarray(choices)[best]))
            remaining[subset] = np.where(stop,0,1+q[best[groups],np.arange(len(groups))])
        self.mean = remaining[()].mean()

    def action(self,obs):
        return self.actions[tuple(sorted(obs))].get(encode(signature(obs,self.radius)))


class Policies:
    def __init__(self,x,draws,seed):
        self.tree = Tree(x)
        self.ordinal = {name:self.tree.solve(prior)[0] for name,prior in
                        [('uniform',np.ones(120)/120),('gp',ordinal_prior(draws))]}
        shuffled = np.random.default_rng(seed+1).permuted(draws,axis=1)
        self.draws = dict(gap_gp=draws,gap_shuffle=shuffled)

    def choose(self,obs,name,plan):
        subset = tuple(sorted(obs))
        degree = max((i for i in ITEMS if i not in obs),key=lambda i:self.tree.degree[i])
        if name=='degree':
            return degree,0
        if plan is not None:
            action = plan.action(obs)
        else:
            mask = sum(1<<j for j in subset)
            order = tuple(sorted(subset,key=lambda j:(obs[j],j)))
            h = self.tree.keys[mask][order]
            action = self.ordinal[name][mask][h] if self.tree.stop[mask][h]<0 else None
        return (int(action),0) if action is not None else (degree,1)

    def replay(self,name,rules,radius,query):
        plan = GapPlan(rules,self.draws[name],radius) if name in self.draws else None
        obs = {}
        fallback = 0
        while True:
            result = verdict(bounds(rules,obs),radius)
            if result is not None:
                return dict(path=''.join(map(str,obs)),calls=len(obs),choice=result,
                            fallback=fallback,prior='' if plan is None else plan.mean)
            i,f = self.choose(obs,name,plan)
            if i in obs:
                raise ValueError('repeated query')
            obs[i] = query(i)
            fallback += f
