"""Independent prefix DP and interval splitting. Does not call the native solver."""
import gzip,hashlib,json,math
from functools import lru_cache
from collections import Counter
import numpy as np


def pred(order):
    result=[0]*len(order)
    seen=0
    for i in order:
        result[i]=seen
        seen|=1<<i
    return tuple(result)


def worst(a,b,forced):
    """Append the first remaining item and charge each incurred inversion."""
    @lru_cache(None)
    def dp(mask):
        if not mask:return 0
        score=-1000
        t=mask
        while t:
            x=(t&-t).bit_length()-1
            t&=t-1
            if not (forced[x]&mask):
                gain=(a[x]&mask).bit_count()-(b[x]&mask).bit_count()
                score=max(score,gain+dp(mask^(1<<x)))
        return score
    value=dp((1<<len(a))-1)
    dp.cache_clear()
    return value


def winners(before,lo,hi):
    edges=tuple(sum(1<<j for j,h in enumerate(hi) if h<l) for l in lo)
    return tuple(i for i,a in enumerate(before)
                 if all(a==b or worst(a,b,edges)<=0 for b in before))


def can_win(a,menu,lo,hi,budget):
    """Independent disproof by optimistic edges and splitting origin domains.

    For each rival force ALL individually attainable pro-a discordances.
    If the rival still beats a, the transitive subset of opposing edges
    followed in its witness can be attained in every refinement. Otherwise,
    if every optimistic edge can be jointly forced, a can win. On conflict
    partition an interior coordinate of the conflicting path at the first
    required increase. No search-budget expiry counts as proof.
    """
    budget[0]-=1
    if budget[0]<0:return None
    n=len(a)
    w=(0,)+(1,)*(n-1)
    optimistic=[0]*n
    for b in menu:
        if a==b:continue
        forced=[0]*n
        for x in range(n):
            t=a[x]&~b[x]
            while t:
                j=(t&-t).bit_length()-1
                t&=t-1
                if lo[j]+w[j]<hi[x]-w[x]:
                    forced[x]|=1<<j
            optimistic[x]|=forced[x]
        if worst(a,b,forced)>0:return False
    origin=list(lo)
    for x in sorted(range(n),key=lambda j:a[j].bit_count()):
        for j in range(n):
            if optimistic[x]>>j&1:
                wanted=origin[j]+w[j]+1
                if wanted+w[x]>hi[x]:
                    if origin[j]<=lo[j]:raise ArithmeticError("missing split point")
                    for side in range(2):
                        low=list(lo);high=list(hi)
                        if side:low[j]=origin[j]
                        else:high[j]=origin[j]-1+w[j]
                        found=can_win(a,menu,low,high,budget)
                        if found is not False:return found
                    return False
                origin[x]=max(origin[x],wanted)
    return True


def check_trace(row,table):
    n=len(table['z'])
    price=row['prices']
    levels=[0]*n
    lo=[-10**9]*n
    hi=[10**9]*n
    total=0
    if row['xhash']!=table['hash'] or row['steps'][0]!=[0,3,0,0,price[3],0]:
        raise ValueError('features or anchor')
    for i,k,l,h,cost,score in row['steps']:
        if not (0<=i<n and levels[i]<k<=3 and math.isfinite(score)):raise ValueError('action')
        fee=price[k]-(price[levels[i]] if row['credit'] else 0)
        if fee!=cost:raise ValueError('fee')
        total+=fee
        if i:
            width=2**(3-k)
            base=table['z'][i]-table['z'][i]%width
            if (l,h)!=(base,base+width):raise ValueError('wrong cell')
        levels[i]=k
        lo[i],hi[i]=l,h
    if row['cost']!=total:raise ValueError('total')
    choice=row['decision']
    if (choice==-1 and table['full']) or (choice!=-1 and choice not in table['full']):
        raise ValueError('full decision mismatch')
    key=(tuple(levels),choice)
    if key not in table['cache']:
        menu=table['menu']
        if choice>=0:
            if choice not in winners(menu,lo,hi):raise ValueError('premature acceptance')
        else:
            for a in menu:
                if can_win(a,menu,lo,hi,[4096]) is not False:
                    raise ValueError('unverified negative')
        table['cache'].add(key)
    return min(levels)<3


def prepare(X,y):
    menu=[pred(list(map(int,order))) for order in np.argsort(X,axis=0,kind='stable').T]
    z=[int(round(float(t-y[0])*1e6))//100000 for t in y]
    return dict(z=z,menu=menu,full=winners(menu,z,[0]+[v+1 for v in z[1:]]),
                hash=hashlib.sha256(np.asarray(X,dtype='<f8').tobytes()).hexdigest(),cache=set())


def audit(path,panels):
    tables={}
    stats=Counter()
    seen=set()
    with gzip.open(path,'rt') as stream:
        for line in stream:
            r=json.loads(line)
            n=r['name']
            key=(n,r['seed'],r['policy'],tuple(r['prices']),r['credit'])
            if key in seen:raise ValueError('duplicate log')
            seen.add(key)
            if n not in tables:tables[n]=prepare(*panels[n])
            early=check_trace(r,tables[n])
            outcome='negative' if r['decision']==-1 else 'positive'
            stats[outcome]+=1
            if early:stats['early_'+outcome]+=1
    if set(tables)!=set(panels):raise ValueError('missing panels')
    return dict(stats,panels=len(tables),runs=len(seen),unique_certificates=sum(len(t['cache']) for t in tables.values()))


if __name__=='__main__':
    from .run import dataset,HERE
    for name in ['external','draw64','dev']:
        result=audit(HERE/f'results/{name}.jsonl.gz',dataset('dev' if name=='dev' else 'external'))
        print(name,result,flush=True)
        (HERE/f'results/{name}_audit.json').write_text(json.dumps(result,indent=2)+'\n')
