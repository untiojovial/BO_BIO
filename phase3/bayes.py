"""Exact finite-prior Bellman benchmark. A zero level is the entire known box."""
from itertools import product, permutations
from pathlib import Path
from multiprocessing import Pool
import csv
import numpy as np
from phase2.policy import Panel

ROOT = Path(__file__).parent/'results'
PRICE = (0, 1, 3, 9)
MODELS = ('gp', 'shuffle', 'uniform')


def panels():
    rng = np.random.default_rng(31771)
    for j in range(32):
        x = rng.normal(0, .45, (5,1)) + rng.normal(0, .35, (5,3))
        yield j, x - np.median(x, axis=0)


class Grid:
    def __init__(self, x):
        self.panel = p = Panel(x)
        self.d = d = len(x)-1
        self.worlds = z = np.array(list(product(range(-4,4), repeat=d)), dtype=np.int32)
        self.size = len(z)
        residual = (z+.5)*.4 - p.mu
        logp = -.5*((residual @ np.linalg.inv(p.C))*residual).sum(axis=1)
        weight = np.exp(logp-logp.max())
        prob = (weight/weight.sum()).reshape((8,)*d)
        shuffled = np.mean([prob.transpose(a) for a in permutations(range(d))],axis=0)
        self.laws = dict(gp=prob.ravel(), shuffle=shuffled.ravel(),
                         uniform=np.full(self.size,1/self.size))
        self.levels = sorted(product(range(4), repeat=d),key=sum,reverse=True)
        self.start = (0,)*d
        self.choices, self.stop, self.groups, self.heur = {}, {}, {}, {}
        for s in self.levels:
            actions = []
            for i,l in enumerate(s):
                for k in range(l+1,4):
                    t = s[:i]+(k,)+s[i+1:]
                    actions.append((i,k,t))
            self.choices[s] = actions
            widths = 2**(3-np.array(s))
            cell = (z+4)//widths
            code = np.ravel_multi_index(cell.T,tuple(2**np.array(s)))
            self.groups[s] = code
            _, ind = np.unique(code, return_index=True)
            low = np.column_stack((np.zeros(len(ind),int), cell[ind]*widths-4))
            high = low+np.r_[0,widths]
            status = np.array([p.s.status(l.tolist(),h.tolist(),-1) for l,h in zip(low,high)])
            self.stop[s] = (status != -2)[code]
            if not actions:
                if not self.stop[s].all():
                    raise ArithmeticError('unresolved leaves')
                continue
            active = high[:,:,None] >= low[:,None,:]
            deg = (p.edges*active*active.transpose(0,2,1)).sum(axis=2)
            next_ids = [j for j,(i,k,_) in enumerate(actions) if k == s[i]+1]
            order = sorted(next_ids,key=lambda j:(s[actions[j][0]],-p.degree[actions[j][0]+1],actions[j][0]))
            ranked = np.array([deg[:,actions[j][0]+1] for j in order])
            self.heur[s] = (np.array(order)[ranked.argmax(axis=0)][code],
                            np.full(self.size,order[0],int))

    def costs(self, fee):
        return {s:[PRICE[k]-PRICE[s[i]]+fee for i,k,_ in self.choices[s]]
                for s in self.levels}

    def hindsight(self, costs):
        # F(s,x) may condition on the hidden world even before the next query.
        values = {}
        for s in self.levels:
            options = [c+values[t] for c,(_,_,t) in zip(costs[s],self.choices[s])]
            values[s] = (np.where(self.stop[s],0,np.minimum.reduce(options))
                         if options else np.zeros(self.size,dtype=np.int16))
        return values

    def plan(self, costs, prior, foresight):
        # For each valid state, conditional averaging maps world costs to a
        # single decision per information set. Store values repeated by world.
        one, two, opt, actions = {}, {}, {}, {}
        for s in self.levels:
            if not self.choices[s]:
                one[s] = two[s] = opt[s] = np.zeros(self.size)
                continue
            group = self.groups[s]
            mass = np.bincount(group,prior)
            if np.any(mass<=0):
                raise ArithmeticError('incomplete support')
            policies = []
            for target, cont in ((one,foresight),(two,one),(opt,opt)):
                q = np.stack([c+np.bincount(group,prior*cont[t])/mass
                              for c,(_,_,t) in zip(costs[s],self.choices[s])])
                # Stable deterministic ties, within 1e-11 units of minimum.
                best = q.min(axis=0)
                choice = (q <= best+1e-11).argmax(axis=0)
                policies.append(choice[group])
                target[s] = np.where(self.stop[s],0.,best[group])
            if np.any(one[s] > two[s]+1e-9) or np.any(two[s] > opt[s]+1e-9):
                raise ArithmeticError('information relaxation violated')
            actions[s] = np.array(policies)
        return actions, [v[self.start][0] for v in (one,two,opt)]

    def evaluate(self, costs, policy, fee):
        # Replay every world; the policy table can see only its state.
        ix = np.arange(self.size)
        spent = np.zeros((policy[self.start].shape[0],self.size),int)
        queries = np.zeros_like(spent)
        for m in range(len(spent)):
            reach = {self.start:ix}
            for s in reversed(self.levels):
                if s not in reach:
                    continue
                ids = reach.pop(s)
                ids = ids[~self.stop[s][ids]]
                if not len(ids):
                    continue
                choice = policy[s][m,ids]
                for j in np.unique(choice):
                    which = ids[choice == j]
                    _,_,t = self.choices[s][j]
                    spent[m,which] += costs[s][j]
                    queries[m,which] += 1
                    reach[t] = np.concatenate((reach[t],which)) if t in reach else which
            if reach:
                raise ArithmeticError('unreached states')
        return spent+PRICE[3]+fee, queries+1


def run(item):
    idx,x = item
    g = Grid(x)
    root = g.start
    rows, scores, diagnostic = [], [], []
    for law,p in g.laws.items():
        for truth,t in g.laws.items():
            scores.append(dict(panel=idx,model=law,truth=truth,
                               joint_nll=float(-t @ np.log(p)),ess=float(1/(p@p)),
                               kl=float(t @ np.log(t/p))))
    for fee in (0,2):
        costs = g.costs(fee)
        fore = g.hindsight(costs)
        plans, bounds = {}, {}
        for law,p in g.laws.items():
            plans[law], bounds[law] = g.plan(costs,p,fore)
        names = [law+'_'+h for law in MODELS for h in ('one','two','optimal')] + ['degree','rounds']
        policy = {s:np.vstack([*(plans[k][s] for k in MODELS),*g.heur[s]])
                  for s in g.heur}
        paid, counts = g.evaluate(costs,policy,fee)
        oracle = fore[root]+PRICE[3]+fee
        if np.any(paid < oracle):
            raise ValueError('hindsight')
        for truth,p in g.laws.items():
            low1, low2, value = np.array(bounds[truth])+PRICE[3]+fee
            if abs(value-paid[names.index(truth+'_optimal')]@p)>1e-8:
                raise ValueError('Bellman replay')
            if low1 < oracle@p-1e-9 or (paid@p < value-1e-8).any():
                raise ValueError('risk order')
            diagnostic.append(dict(panel=idx,fee=fee,truth=truth,oracle=oracle@p,
                                   lb1=low1,lb2=low2,bayes=value))
            for j,name in enumerate(names):
                i,k,_ = g.choices[root][policy[root][j,0]]
                rows.append(dict(panel=idx,fee=fee,truth=truth,policy=name,
                                 cost=paid[j]@p,queries=counts[j]@p,regret=paid[j]@p-value,
                                 first_item=i+1 if not g.stop[root][0] else '',
                                 first_level=k if not g.stop[root][0] else ''))
    return rows,scores,diagnostic


def save(name,rows):
    with (ROOT/name).open('w') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    data = list(panels())
    save('features.csv',[dict(panel=j,item=i,p0=a,p1=b,p2=c)
                         for j,x in data for i,(a,b,c) in enumerate(x)])
    with Pool(3) as pool:
        results = list(pool.imap(run,data))
    for name,blocks in zip(('policies.csv','scores.csv','bounds.csv'),zip(*results)):
        save(name,[r for b in blocks for r in b])


if __name__ == '__main__':
    main()
