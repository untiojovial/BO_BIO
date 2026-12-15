"""Rank-only feedback. All optimizers use the same feasibility condition."""
from itertools import combinations, permutations
import numpy as np
from phase2.policy import Panel
from phase3.robust import game

N = 5
ALL = tuple(permutations(range(N)))
WORLD = np.array(ALL)
MASKS = tuple(sorted(range(1<<N),key=int.bit_count,reverse=True))
MODELS = ('gp','uniform','gfn2')
ARMS = ('full','degree','uniform','gp','robust')


def rank(energies):
    return tuple(sorted(energies,key=lambda i:(round(float(energies[i])*1e7),i)))


def law(x,seed):
    p = Panel(x)
    rng = np.random.default_rng(seed)
    noise = rng.standard_normal((4096,N-1)) @ np.linalg.cholesky(p.C).T
    def prob(center):
        scores = np.column_stack((np.zeros(len(noise)),noise+center))
        sample = np.argsort(scores,axis=1,kind='stable')
        hist = {v:.5 for v in ALL}
        for row in sample:
            hist[tuple(row)] += 1
        w = np.array(list(hist.values()))
        return w/w.sum()
    return np.stack((prob(p.mu), np.full(len(ALL),1/len(ALL)),prob(x[1:,0]-x[0,0])))


class Tree:
    def __init__(self,x):
        pos = np.argsort(WORLD,axis=1)
        methods = np.argsort(x,axis=0,kind='stable').T
        loss = np.stack([sum(pos[:,a]>pos[:,b] for a,b in combinations(m,2))
                         for m in methods],axis=1)
        winner = loss==loss.min(axis=1,keepdims=True)
        self.groups, self.stop, self.actions = {},{},{}
        self.keys = {}
        for mask in MASKS:
            obs = [tuple(i for i in t if (mask>>i)&1) for t in ALL]
            keys = {v:i for i,v in enumerate(dict.fromkeys(obs))}
            self.keys[mask] = keys
            group = self.groups[mask] = np.array([keys[o] for o in obs])
            common = np.ones((len(keys),len(methods)),bool)
            np.logical_and.at(common,group,winner)
            self.stop[mask] = np.where(common.any(axis=1),common.argmax(axis=1),-1)
            self.actions[mask] = [i for i in range(N) if not mask>>i&1]
        votes = np.argsort(methods,axis=1).T
        count = (votes[:,None,:] < votes[None,:,:]).sum(axis=2)
        self.degree = (count*(len(methods)-count)).sum(axis=1)

    def solve(self,prior):
        # Unnormalized conditional costs avoid division by rare event probabilities.
        effort, policy, replay = {},{},{}
        for m in MASKS:
            g = self.groups[m]
            done = self.stop[m]>=0
            if done.all():
                effort[m] = np.zeros(len(ALL))
                replay[m] = np.zeros(len(ALL))
                continue
            choices = self.actions[m]
            q = np.stack([np.bincount(g,prior*(1+effort[m|1<<a])) for a in choices])
            prob = np.bincount(g,prior)
            best = q.min(axis=0)
            ids = (q<=best+1e-11*prob).argmax(axis=0)
            policy[m] = np.array(choices)[ids]
            effort[m] = np.where(done,0,best/prob)[g]
            times = np.stack([1+replay[m|1<<a] for a in choices])
            replay[m] = np.where(done[g],0,times[ids[g],np.arange(len(g))])
        if abs(prior@replay[0]-effort[0][0])>1e-8:
            raise ValueError('Bellman replay')
        return policy,replay[0]

    def choose(self,energies,policy):
        m = sum(1<<i for i in energies)
        g = self.keys[m][rank(energies)]
        verdict = int(self.stop[m][g])
        if verdict>=0:
            return verdict,None
        if policy is None:
            return -1,max(self.actions[m],key=lambda i:self.degree[i])
        return -1,int(policy[m][g])


def prepare(x,seed,arm):
    tree = Tree(x)
    if arm in ('full','degree'):
        return tree,None,{}
    if arm=='uniform':
        plan,_ = tree.solve(np.full(len(ALL),1/len(ALL)))
        return tree,plan,{}
    priors = law(x,seed)
    if arm=='gp':
        return tree,tree.solve(priors[0])[0],{}
    if arm!='robust':
        raise ValueError(arm)
    plans, risks, mixtures = [], [], []
    def add(y):
        plan,queries = tree.solve(y@priors)
        plans.append(plan)
        risks.append(priors@queries)
        mixtures.append(y.tolist())
        return risks[-1]@y
    opt = np.array([add(y) for y in np.eye(3)])
    for _ in range(60):
        matrix = np.array(risks)-opt
        xdist,y = game(matrix)
        upper = (xdist@matrix).max()
        lower = add(y)-y@opt
        if lower>upper+1e-8:
            raise ArithmeticError('minimax gap')
        if upper-lower<=.001:
            chosen = int(np.random.default_rng(seed+11).choice(len(xdist),p=xdist))
            meta = dict(upper=upper,lower=lower,choice=chosen,priors=mixtures,
                        probabilities=xdist.tolist(),risks=np.array(risks).tolist(),
                        matched=opt.tolist(),adversary=y.tolist())
            return tree,plans[chosen],meta
    raise ArithmeticError('unresolved game')
