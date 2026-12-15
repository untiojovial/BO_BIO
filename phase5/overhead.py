"""Exploratory additive query overhead relative to the instance certificate."""
import numpy as np
from .cohort import OUT,save
from .plans import Lattice,ARMS
from .bounds import all_costs


def floors(t,legal):
    # Propagate the earliest certifying subset along ALL acquisition paths.
    earliest = np.full(1,t.n)
    for k,a in enumerate(t.child):
        stop = legal[t.offset[k]:t.offset[k+1]]!=0
        earliest = np.minimum(earliest,np.where(stop,k,t.n))
        new = np.full(len(t.lookup[k+1]),t.n)
        np.minimum.at(new,a,earliest[:,None,None])
        earliest = new
    return earliest


def minimax_excess(t,legal,floor):
    # At a terminal history the adversary may choose the smallest compatible floor.
    levels = t.reduce(floor,np.minimum)
    value = -floor
    policy = []
    for k in reversed(range(t.n)):
        stop = legal[t.offset[k]:t.offset[k+1]]!=0
        q = 1+value[t.child[k]].max(axis=2)
        # value subtracts the already paid length for non-root positions.
        value = np.where(stop,-levels[k],q.min(axis=1))
        policy.append(t.actions[k][np.arange(len(q)),q.argmin(axis=1)])
    return value.item(),np.concatenate(policy[::-1])


def analyze(n):
    t = Lattice(n)
    with np.load(OUT/f'plans{n}.npz') as data:
        for i,plans,legal in zip(data['ids'],data['actions'],data['legal'],strict=True):
            floor = floors(t,legal)
            overhead,action = minimax_excess(t,legal,floor)
            costs = all_costs(t,action,legal)
            if (costs<floor).any() or (costs-floor).max()!=overhead:
                raise ArithmeticError('adversarial replay')
            out = dict(id=i,n=n,overhead=overhead,mean_floor=floor.mean(),max_floor=floor.max())
            for arm in ['gp','uniform']:
                gap = all_costs(t,plans[ARMS.index(arm)],legal)-floor
                if gap.min()<0:
                    raise ArithmeticError('certificate floor')
                out[arm+'_max'] = gap.max()
                out[arm+'_mean'] = gap.mean()
            yield out


if __name__=='__main__':
    save(OUT/'overhead.csv',list(analyze(5))+list(analyze(7)))
