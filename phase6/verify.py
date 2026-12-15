"""Independent checker using all permutations and integer constraints on all pairs.

This module does not import the certificate compiler or the acquisition code.
"""
from pathlib import Path
from itertools import permutations,combinations,product
from multiprocessing import Pool
import argparse
import csv
import math
import z3

ROOT = Path(__file__).parent/'results'
ALL = tuple(permutations(range(5)))
SETS = tuple(''.join(map(str,s)) for k in range(6) for s in combinations(range(5),k))
RADII = (0,10000,25000,50000,100000,200000,500000)


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def require(ok,why):
    if not ok:
        raise ValueError(why)


def incompatible(x,m,k):
    result = []
    for order in ALL:
        loss = [sum((x[u][j],u)>(x[v][j],v) for u,v in combinations(order,2)) for j in range(3)]
        if loss[m]-min(loss)>k:
            result.append(tuple(combinations(order,2)))
    return result


def direct(bad,y):
    # First radius at which any adverse order can be realized, minus one.
    def limit(pairs):
        separation = max([0]+[y[u]-y[v] for u,v in pairs if u in y and v in y])
        return (separation-1)//2
    return min(map(limit,bad),default=math.inf)


class Independent:
    def __init__(self,bad):
        self.z = z3.IntVector('center',5)
        self.r = z3.Int('radius')
        self.s = z3.Solver()
        self.s.set(timeout=10000)
        for pairs in bad:
            self.s.add(z3.Or([self.z[u]-self.z[v]>2*self.r for u,v in pairs]))

    def check(self,y,r,expected):
        self.s.push()
        self.s.add(self.r==r,*[self.z[i]==v for i,v in y.items()])
        status = self.s.check()
        self.s.pop()
        require(status==(z3.sat if expected else z3.unsat),(y,r,expected,status))


def verify(task):
    (source,i),inputs,rows = task
    y = [int(a['micro_kcal']) for a in inputs]
    x = [[float(a[j]) for j in ('gfn2','gfn1','mmff')] for a in inputs]
    require([int(a['item']) for a in inputs]==list(range(5)),'order')
    require(y==[round(float(a['hartree'])*627.5094740631*1e6) for a in inputs],'units')
    checked = calls = 0
    for k,m in product(range(2),range(3)):
        bad = incompatible(x,m,k)
        solver = Independent(bad)
        for s in SETS:
            row = rows[k,s]
            obs = {int(j):y[int(j)] for j in s}
            g,p = (float(row[f'{a}{m}']) for a in ('g','p'))
            require(g==direct(bad,obs),(source,i,s,k,m,'positive bound'))
            require(g<=p and p>=-1,'range')
            if math.isinf(p):
                # Beyond the full spread, no path can join two measured centres.
                solver.check(obs,max(y)-min(y)+1,True)
            else:
                require(p.is_integer(),'nonintegral')
                if p>=0:
                    solver.check(obs,int(p),True)
                    calls += 1
                solver.check(obs,int(p)+1,False)
            calls += 1
            checked += 1
    return dict(source=source,id=i,threshold_pairs=checked,solver_checks=calls)


def audit(out,workers):
    inputs = load(out/'energies.csv')
    keys = list(dict.fromkeys((a['source'],a['id']) for a in inputs))
    require(len(keys)==40,'missing panels')
    tables = {k:{} for k in keys}
    for a in load(out/'thresholds.csv'):
        table = tables[a['source'],a['id']]
        state = int(a['k']),a['subset']
        require(state not in table,'duplicate')
        table[state] = a
    tasks = [(key,[a for a in inputs if (a['source'],a['id'])==key],tables[key]) for key in keys]
    with Pool(workers) as pool:
        report = pool.map(verify,tasks,chunksize=1)
    panels = {}
    for a in load(out/'panels.csv'):
        key = a['source'],a['id']
        r,k = int(a['r']),int(a['k'])
        require((key,r,k) not in panels and r in RADII and k in (0,1),'duplicate or grid')
        states = {}
        for s in SETS:
            row = tables[key][k,s]
            good = {j for j in range(3) if float(row[f'g{j}'])>=r}
            if good or all(float(row[f'p{j}'])<r for j in range(3)):
                states[s] = good or {-1}
        first = next(iter(states))
        require(len(first)==int(a['floor']) and a['witness']==first,'minimum')
        require(int(a['mask'])==sum(1<<j for j in states['01234'] if j>=0),'mask')
        panels[key,r,k] = states
    require(len(panels)==560,'incomplete panel grid')
    seen = set()
    for a in load(out/'traces.csv'):
        key = (a['source'],a['id']),int(a['r']),int(a['k'])
        arm = a['arm']
        require(arm in ('degree','uniform','gp','gap_gp','gap_shuffle') and (key,arm) not in seen,'arm')
        seen.add((key,arm))
        states = panels[key]
        path = a['path']
        require(len(path)==len(set(path))==int(a['calls']),'path')
        for j in range(len(path)):
            require(''.join(sorted(path[:j])) not in states,'late stop')
        require(int(a['choice']) in states[''.join(sorted(path))],'unsafe stop')
    require(len(seen)==2800,'missing decisions')
    with (out/'verification.csv').open('w') as stream:
        writer = csv.DictWriter(stream,list(report[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(report)
    print(len(seen),'decisions',sum(a['threshold_pairs'] for a in report),'pairs',
          sum(a['solver_checks'] for a in report),'Z3 checks')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=ROOT)
    parser.add_argument('--workers',type=int,default=3)
    args = parser.parse_args()
    audit(args.out,args.workers)
