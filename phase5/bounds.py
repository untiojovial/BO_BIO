"""Label-free stress test added after prior simulation, before reference access."""
import numpy as np
from .cohort import OUT,save
from .inputs import selected
from .plans import Lattice,ARMS


def all_costs(t,actions,legal):
    # Evaluate one frozen strategy on all n! possible truths in parallel.
    state = np.zeros(len(t.pos),dtype=int)
    rows = np.arange(len(state))
    bought = []
    costs = np.zeros(len(state),int)
    for k in range(t.n):
        node = state+t.offset[k]
        live = legal[node]==0
        costs += live
        item = actions[node]
        position = t.pos[rows,item]
        insertion = sum((b<position for b in bought),np.zeros_like(rows))
        index = (t.actions[k][state]==item[:,None]).argmax(axis=1)
        state = t.child[k][state,index,insertion]
        bought.append(position)
    return costs


def worst_depth(t,legal):
    depth = np.zeros(len(t.pos),int)
    for k in reversed(range(t.n)):
        nonterminal = legal[t.offset[k]:t.offset[k+1]]==0
        depth = nonterminal*(1+depth[t.child[k]].max(axis=2).min(axis=1))
    return int(depth[0])


def evaluate(n):
    t = Lattice(n)
    cohort = {int(r['id']):r for r in selected()}
    rows = []
    with np.load(OUT/f'plans{n}.npz') as data:
        for i,plans,legal in zip(data['ids'],data['actions'],data['legal'],strict=True):
            costs = np.array([all_costs(t,a,legal) for a in plans])
            gp = costs[ARMS.index('gp')]
            delta = costs[ARMS.index('uniform')]-gp
            rows.append(dict(id=i,n=n,minimum=gp.min(),maximum=gp.max(),
                             best_worst=worst_depth(t,legal),gain_min=delta.min(),
                             gain_max=delta.max(),worlds=len(gp),gain_worlds=sum(delta>0),
                             loss_worlds=sum(delta<0)))
    strict = [r for r in rows if cohort[r['id']]['old_family']=='0']
    family = np.array([cohort[r['id']]['family'] for r in strict])
    for name in ('maximum','best_worst','minimum','gain_min','gain_max'):
        x = np.array([r[name] for r in strict])
        values = np.array([x[family==f].mean() for f in sorted(set(family))])
        if 'gain' not in name:
            values = 1-values/n
        rep = np.random.default_rng(50311).choice(values,(20000,len(values))).mean(axis=1)
        print(n,name,values.mean(),np.quantile(rep,.05))
    return rows


if __name__=='__main__':
    save(OUT/'bounds.csv',evaluate(5)+evaluate(7))
