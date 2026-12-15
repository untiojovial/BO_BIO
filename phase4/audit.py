"""Verification by direct permutations. No PySCF, acquisition or planner imports."""
from pathlib import Path
import csv
import hashlib
import json
from itertools import permutations, combinations
import numpy as np

ROOT = Path(__file__).parent/'results'
ARMS = ('full','degree','uniform','gp','robust')
IDS = tuple(range(5))


def require(flag,label):
    if not flag:
        raise ValueError(label)


def read(path):
    with path.open() as stream:
        return [json.loads(line) for line in stream]


def write(path,rows):
    with path.open('w') as stream:
        w = csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def key(energy,i):
    return round(energy*10000000), i


def answers(x):
    # Compute loss by pair signs, directly from candidate energy columns.
    table = {}
    for perm in permutations(IDS):
        loss = [sum((x[i][m],i)>(x[j][m],j) for i,j in combinations(perm,2)) for m in range(3)]
        table[perm] = {j for j,c in enumerate(loss) if c==min(loss)}
    return table


def common(table,measured):
    known = tuple(sorted(measured,key=lambda i:key(measured[i],i)))
    return set.intersection(*(w for t,w in table.items() if tuple(i for i in t if i in measured)==known))


def least(table,y):
    t = tuple(sorted(IDS,key=lambda i:key(y[i],i)))
    # A certificate must block every permutation defeating its chosen method
    # by buying both endpoints of some inversion against the true order.
    constraints = {}
    for a in table[t]:
        constraints[a] = [{(1<<u)|(1<<v) for u,v in combinations(t,2) if q.index(v)<q.index(u)}
                          for q,ws in table.items() if a not in ws]
    for mask in sorted(range(32),key=int.bit_count):
        for a,blocks in constraints.items():
            if all(any(e&mask==e for e in clause) for clause in blocks):
                require(a in common(table,{i:y[i] for i in IDS if mask>>i&1}),'minimum')
                return mask.bit_count(),mask,a
    raise ValueError('missing certificate')


def digest(row):
    b = b''.join(np.array(row[name],dtype=dtype).tobytes() for name,dtype in
                 [('numbers',np.int32),('xyz',float),('x',float)])
    return hashlib.sha256(b).hexdigest()


def primary(row,table,ref):
    obs = {}
    for step in row['steps']:
        i,e = step['i'],step['energy']
        require(i in IDS and i not in obs and step['gap']>0 and np.isfinite(e),'bad step')
        if row['arm']!='full':
            require(not common(table,obs),'purchase after certificate')
        require(key(e,i)==key(ref[i],i),'key mismatch')
        obs[i] = e
    require(row['decision'] in common(table,obs),'unsafe stop')
    return max([abs(e-ref[i]) for i,e in obs.items()]+[0.])


def secondary(row,table,y):
    states,errors = {},[]
    for step in row['steps']:
        i = step['i']
        require((step['action']=='new')==(i not in states),'bad transition')
        k = states.get(i,-1)+1
        require(step['interval']==row['sensors'][str(i)]['history'][k],'interval mismatch')
        states[i] = k
    require(set(states)==set(map(int,row['sensors'])),'hidden geometry')
    require(len(row['audit_only'])==sum(2-k for k in states.values()),'extra work mismatch')
    limits = {}
    for i,k in states.items():
        h = row['sensors'][str(i)]['history']
        require(len(h)==3 and h[2][0]==h[2][1],'unverified refinement')
        for a,b in zip(h,h[1:]):
            require(a[0]<=b[0]<=b[1]<=a[1],'non-nested bounds')
            require(a[0]<=y[i]<=a[1],'missed full reference')
        require(key(h[2][0],i)==key(y[i],i),'staged rank mismatch')
        errors.append(abs(h[2][0]-y[i]))
        limits[i] = [round(v*1e7) for v in h[k]]
    # Independently rule out every reversal forced by the rounded boxes.
    viable = [t for t in table if all(limits[u][0]<=limits[v][1]
              for u,v in combinations([i for i in t if i in states],2))]
    if all(k==2 for k in states.values()):
        viable = [t for t in viable if all(key(y[u],u)<key(y[v],v)
                  for u,v in combinations([i for i in t if i in states],2))]
    require(viable and all(row['decision'] in table[t] for t in viable),'unsafe partial decision')
    return max(errors+[0.])


def load(root=ROOT,with_staged=True):
    records = {}
    for j in range(20):
        block = read(root/'live'/f'panel_{j:02}.jsonl')
        require(sorted(r['arm'] for r in block)==sorted(ARMS),'arm completeness')
        require(all(r['panel']==j and 'error' not in r for r in block),'panel mismatch')
        records[j] = {r['arm']:r for r in block}
    if with_staged:
        staged = read(root/'staged.jsonl')
        require(sorted(r['panel'] for r in staged)==list(range(20)),'missing staged')
        for r in staged:
            records[r['panel']]['staged'] = r
    return records


def audit(records):
    minima,delta,delta2 = [],[],[]
    for j,arms in records.items():
        r = arms['full']
        y = {s['i']:s['energy'] for s in r['steps']}
        require(set(y)==set(IDS),'incomplete reference')
        require(len({digest(a) for a in arms.values()})==1,'different designs')
        table = answers(r['x'])
        n,m,a = least(table,y)
        first = common(table,{})
        minima.append(dict(panel=j,smiles=r['smiles'],minimum=n,mask=m,method=a,
                           unanimous=int(bool(first)),winners=len(common(table,y)),
                           min_gap_Eh=min(abs(y[k]-y[l]) for k,l in combinations(IDS,2))))
        for kind,row in arms.items():
            require(row['digest']==digest(row),'hash')
            require(row['decision'] in common(table,y),'reference outcome')
            if kind=='staged':
                delta2.append(secondary(row,table,y))
                require(len(row['sensors'])>=n,'staged minimum')
            else:
                delta.append(primary(row,table,y))
                require(len(row['steps'])>=n,'minimum query bound')
    return minima,dict(primary=len(delta),staged=len(delta2),max_primary_error_Eh=max(delta),
                       max_staged_error_Eh=max(delta2,default=None),unanimous=sum(u['unanimous'] for u in minima),
                       minimum_queries=sum(u['minimum'] for u in minima))


if __name__=='__main__':
    minima,report = audit(load())
    print(report)
    write(ROOT/'minima.csv',minima)
    (ROOT/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
