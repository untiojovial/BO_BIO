"""After the main run: integrate policy randomization and vary ranking definitions."""
from functools import lru_cache
from itertools import combinations
import numpy as np
from .audit import load, answers, common, least, write, require, ROOT, IDS
from .order import Tree, law
from .chem import key, FACTOR


def any_world_floor(table):
    # Minimum number of purchased coordinates for each of the 120 true orders.
    floor = {p:len(p) for p in table}
    for n in range(5):
        for obs in combinations(IDS,n):
            groups = {}
            for t in table:
                q = tuple(i for i in t if i in obs)
                groups.setdefault(q,[]).append(t)
            for orders in groups.values():
                if set.intersection(*(table[t] for t in orders)):
                    for t in orders:
                        floor[t] = min(floor[t],n)

    @lru_cache(None)
    def exact(history):
        seen = set(history)
        worlds = [t for t in table if tuple(i for i in t if i in seen)==history]
        if set.intersection(*(table[t] for t in worlds)):
            return all(floor[t]==len(seen) for t in worlds)
        if min(floor[t] for t in worlds)<=len(seen):
            return False
        for i in set(IDS)-seen:
            if all(exact(history[:j]+(i,)+history[j:]) for j in range(len(history)+1)):
                return True
        return False
    return floor,exact(())


def tolerance(table,y,width):
    # Full-panel sensitivity. Every coordinate may vary independently by width/2.
    good = [t for t in table if all((y[i]-y[j])*FACTOR<=width for i,j in combinations(t,2))]
    return set.intersection(*(table[t] for t in good))


def main():
    rows = []
    distribution = np.array([1.])
    for j,b in load().items():
        f = b['full']
        x = np.array(f['x'])
        table = answers(x)
        floor,always = any_world_floor(table)
        y = {s['i']:s['energy'] for s in f['steps']}
        hf = {s['i']:s['hf'] for s in f['steps']}
        order = tuple(sorted(y,key=lambda i:(round(y[i]*1e7),i)))
        require(floor[order]==least(table,y)[0],'independent lower bound')
        edges = [(i,k) for i,k in combinations(IDS,2)
                 if len({(x[i,m],i)<(x[k,m],k) for m in range(3)})>1]
        game = b['robust']['game']
        tree = Tree(x)
        priors = law(x,key(j))
        observed = np.zeros(6)
        for i,prob in enumerate(game['probabilities']):
            if not prob:
                continue
            policy,cost = tree.solve(np.array(game['priors'][i])@priors)
            require(np.allclose(priors@cost,game['risks'][i],atol=1e-9,rtol=0),'risk mismatch')
            chosen = {}
            while True:
                verdict,item = tree.choose(chosen,policy)
                if item is None:
                    require(verdict in common(table,chosen),'policy certificate')
                    break
                chosen[item] = y[item]
            observed[len(chosen)] += prob
        distribution = np.convolve(distribution,observed)
        d = b['robust']['decision']
        wide = tolerance(table,y,.1)
        rows.append(dict(panel=j,smiles=f['smiles'],edges=len(edges),
                         endpoints=len({v for pair in edges for v in pair}),
                         universal=int(always),floor=floor[order],uniform_mean_floor=np.mean(list(floor.values())),
                         expected=observed@np.arange(6),p_min=observed[floor[order]],
                         rhf_retained=int(d in common(table,hf)),same_set=int(common(table,hf)==common(table,y)),
                         tolerant=int(d in wide),tolerant_possible=int(bool(wide))))
    write(ROOT/'sensitivity.csv',rows)
    write(ROOT/'mixture.csv',[dict(queries=i,probability=p) for i,p in enumerate(distribution) if p>0])
    print({key:sum(r[key] for r in rows) for key in rows[0] if key not in ('smiles','panel')})
    print({i:p for i,p in enumerate(distribution) if p>0})


if __name__=='__main__':
    main()
