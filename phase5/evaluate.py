"""Open external reference only after the policy lock. Direct, independent checks."""
import argparse
from decimal import Decimal
from functools import lru_cache
from itertools import combinations,permutations
import json
import numpy as np
from .cohort import OUT,read,save,source
from .inputs import indices,selected
from .plans import ARMS,features,menu,Lattice


def extract():
    blocks = source().decode().split('$$$$\n')
    rows = []
    for r in selected():
        i = int(r['id'])
        for j,k in enumerate(indices(i)):
            item = blocks[24*i+k]
            try:
                tag = '> <Energy>\n'
                if item.count(tag)!=1:
                    raise ValueError('tag')
                value = item.split(tag)[1].splitlines()[0]
                if not Decimal(value).is_finite():
                    raise ValueError('finite')
            except (IndexError,ArithmeticError,ValueError):
                value = ''
            rows.append(dict(id=i,j=j,slot=k,angle=(k-11)*15,energy=value))
    save(OUT/'labels.csv',rows)


def labels():
    out = {}
    for row in read(OUT/'labels.csv'):
        i,j,k = (int(row[f]) for f in ('id','j','slot'))
        values = out.setdefault(i,[])
        if j!=len(values) or k!=indices(i)[j] or int(row['angle'])!=15*(k-11):
            raise ValueError('misaligned reference')
        values.append(row['energy'])
    return out


@lru_cache(None)
def signs(n):
    # Bit b represents the preference between pair b, oriented by item index.
    pairs = list(combinations(range(n),2))
    worlds = list(permutations(range(n)))
    pattern = np.array([sum((w.index(i)>w.index(j))<<b for b,(i,j) in enumerate(pairs))
                        for w in worlds],np.int32)
    masks = [(sum(1<<b for b,(i,j) in enumerate(pairs) if i in s and j in s),s)
             for k in range(n+1) for s in combinations(range(n),k)]
    return pairs,pattern,dict((s,m) for m,s in masks)


class Check:
    """Enumerate every completion consistent with comparisons actually purchased."""
    def __init__(self,x,y):
        n = len(y)
        pairs,patterns,self.masks = signs(n)
        truth = sum((int(y[i]>y[j])<<b) for b,(i,j) in enumerate(pairs))
        self.difference = patterns^truth
        method = np.array([sum(int(col[i]>col[j])<<b for b,(i,j) in enumerate(pairs))
                           for col in x.T])
        loss = np.bitwise_count(patterns[:,None]^method)
        self.winner = ((loss==loss.min(axis=1,keepdims=True))@[1,2,4]).astype(np.uint8)
        self.full = int(self.winner[self.difference==0].item())
        self.unanimous = int(len(set(method))==1)
        self.y = y
        # Exploratory full-data check for independent +/- 0.05 in native file units.
        strict = sum(int(abs(y[i]-y[j])>Decimal('0.10'))<<b for b,(i,j) in enumerate(pairs))
        self.stable = self.common(strict)

    def common(self,mask):
        return int(np.bitwise_and.reduce(self.winner[(self.difference & mask)==0]))

    def least(self):
        return next(s for s,mask in self.masks.items() if self.common(mask))

    def replay(self,t,legal,policy):
        path = []
        while True:
            order = tuple(sorted(path,key=lambda j:(self.y[j],j)))
            node = t.offset[len(order)]+t.lookup[len(order)][order]
            mask = self.common(self.masks[tuple(sorted(path))])
            if mask!=legal[node]:
                raise ValueError('certificate mismatch')
            if mask and (policy is not None or len(path)==t.n):
                decision = (mask&-mask).bit_length()-1
                if not self.full & (1<<decision):
                    raise ValueError('false certificate')
                return path,decision
            j = len(path) if policy is None else int(policy[node])
            if j in path or j not in range(t.n):
                raise ValueError('invalid action')
            path.append(j)


def audit(n,records,values):
    t = Lattice(n)
    with np.load(OUT/f'plans{n}.npz') as data:
        policies = {i:(a,b) for i,a,b in zip(data['ids'],data['actions'],data['legal'],strict=True)}
    for row in selected():
        i = int(row['id'])
        out = dict(id=i,n=n,family=row['family'],old=int(row['old_family']),unanimous=-1,
                   minimum=-1,subset='',winners=0,tie=-1,cheap_tie=-1,gap='',stable=0)
        errors = {}
        try:
            x = menu(records[i],n)
            y = [Decimal(v) for v in values[i][:n]]
            if len(y)!=n or not all(v.is_finite() for v in y):
                raise ValueError('missing values')
            plans,legal = policies[i]
            check = Check(x,y)
            s = check.least()
            out.update(unanimous=check.unanimous,minimum=len(s),subset=''.join(map(str,s)),
                       winners=check.full,tie=int(len(set(y))!=n),
                       cheap_tie=int(any(len(set(c))!=n for c in x.T)),
                       gap=str(min(abs(a-b) for a,b in combinations(y,2))),stable=check.stable)
        except Exception as exc:
            errors['panel'] = repr(exc)
        for j,name in enumerate(('full',)+ARMS):
            path,dec,count = [],-1,n
            if 'panel' not in errors:
                try:
                    path,dec = check.replay(t,legal,None if j==0 else plans[j-1])
                    if len(path)<out['minimum']:
                        raise ValueError('lower bound')
                    count = len(path)
                except Exception as exc:
                    errors[name] = repr(exc)
            out[name] = count
            out[name+'_path'] = ''.join(map(str,path))
            out[name+'_choice'] = dec
        out['errors'] = json.dumps(errors) if errors else ''
        yield out


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--extract',action='store_true')
    if parser.parse_args().extract:
        extract()
    records,values = features(),labels()
    rows = [r for n in (5,7) for r in audit(n,records,values)]
    save(OUT/'traces.csv',rows)
    print(len(rows),'panels, failures',sum(bool(r['errors']) for r in rows))
