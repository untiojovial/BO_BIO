"""Exploratory Bayes planning at the sharp deterministic per-world overhead cap."""
from decimal import Decimal
import numpy as np
from .bounds import all_costs
from .cohort import OUT,save
from .evaluate import Check,labels
from .overhead import floors,minimax_excess
from .plans import Problem,features,menu,key,ARMS


def constrained(problem,floor,cap):
    t,legal = problem.t,problem.legal
    smallest = t.reduce(floor,np.minimum)
    cost = np.where(t.n-floor<=cap,0.,np.inf)
    policy = []
    for k in reversed(range(t.n)):
        mass = problem.mass[k][:,0]
        q = cost[t.child[k]].sum(axis=2)+mass[:,None]
        best = q.min(axis=1)
        verdict = np.where(k-smallest[k]<=cap,0.,np.inf)
        cost = np.where(legal[k]!=0,verdict,best)
        index = (q<=best[:,None]+1e-11*mass[:,None]).argmax(axis=1)
        policy.append(t.actions[k][np.arange(len(index)),index])
    return cost.item(),np.concatenate(policy[::-1])


def analyze(n,items,y):
    with np.load(OUT/f'plans{n}.npz') as data:
        for i,plans,legal in zip(data['ids'],data['actions'],data['legal'],strict=True):
            x = menu(items[i],n)
            problem = Problem(x,key(50000+int(i)))
            t = problem.t
            floor = floors(t,legal)
            cap,_ = minimax_excess(t,legal,floor)
            expected,actions = constrained(problem,floor,cap)
            gp = all_costs(t,plans[ARMS.index('gp')],legal)
            count = all_costs(t,actions,legal)
            law = problem.mass[-1][:,0]
            price = expected-law@gp
            if ((count-floor).max()!=cap or (count<floor).any() or price < -1e-8 or
                    abs(law@count-expected)>1e-8):
                raise ArithmeticError('cap or expectation')
            if cap and np.isfinite(constrained(problem,floor,cap-1)[0]):
                raise ArithmeticError('unnecessarily large cap')
            check = Check(x,[Decimal(a) for a in y[i][:n]])
            path,result = check.replay(t,legal,actions)
            yield dict(id=i,n=n,cap=cap,unrestricted=int((gp-floor).max()),price=max(price,0),
                       expected=expected,path=''.join(map(str,path)),decision=result,calls=len(path))


if __name__=='__main__':
    items,y = features(),labels()
    save(OUT/'constrained.csv',[row for n in (5,7) for row in analyze(n,items,y)])
