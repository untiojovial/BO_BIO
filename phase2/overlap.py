"""Conservative duplicate screen by element-labelled graph isomorphism."""
import csv,tarfile,hashlib
from collections import Counter
import numpy as np
from .external import coordinates,ELIGIBLE,OVERLAP,ids,CACHE,HERE,get
from .data import dev

RADII={'H':.31,'C':.76,'N':.71,'O':.66,'S':1.05,'P':1.07,'F':.57,'Cl':1.02}
URL='https://codeload.github.com/ghutchis/conformer-benchmark/tar.gz/0109c8ec7cff3c10d3617ed65392fffc81492755'


def formula(atoms):
    return tuple(sorted(Counter(a[0].capitalize() for a in atoms).items()))


def graph(atoms):
    labels=[a[0].capitalize() for a in atoms]
    r=np.array([RADII[x] for x in labels])
    xyz=np.array([a[1:4] for a in atoms],float)
    d=np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
    adj=(d>0)&(d<1.20*(r[:,None]+r[None,:]))
    for _ in range(5):
        labels=[hashlib.sha256((c+'|'+','.join(sorted(labels[j] for j in np.flatnonzero(adj[i])))).encode()).hexdigest()
                for i,c in enumerate(labels)]
    return labels,adj


def match(a,b):
    ca,A=a
    cb,B=b
    if sorted(ca)!=sorted(cb):return False
    options=[[j for j,c in enumerate(cb) if c==label] for label in ca]
    order=sorted(range(len(ca)),key=lambda i:len(options[i]))
    mapping={}
    def dfs(idx):
        if idx==len(order):return True
        i=order[idx]
        for j in options[i]:
            if j in mapping.values() or any(A[i,x]!=B[j,y] for x,y in mapping.items()):continue
            mapping[i]=j
            if dfs(idx+1):return True
            del mapping[i]
        return False
    return dfs(0)


def main():
    pilot=dev()
    geoms=coordinates()
    candidates={}
    for name in ELIGIBLE:
        items=[geoms[k] for k in ids(name)]
        ref=graph(items[0])
        if not all(match(ref,graph(x)) for x in items):raise ValueError(name)
        candidates[name]=(formula(items[0]),ref)
    blob=get(URL,'pilot.tar.gz')
    if hashlib.sha256(blob).hexdigest()!='d86d05785df1558722c3ed184aa196d706ea4131100951240739c07b8549ac50':
        raise ValueError('check archive version')
    count,seen=Counter(),Counter()
    with tarfile.open(CACHE/'pilot.tar.gz',mode='r|gz') as archive:
        for item in archive:
            if not item.name.endswith('.xyz'):continue
            n=item.name.split('/')[-2]
            if n not in pilot:continue
            atoms=[a.split() for a in archive.extractfile(item).read().decode().splitlines()[2:] if a.strip()]
            f=formula(atoms)
            count[n]+=1
            for external,(other,g) in candidates.items():
                if f==other and match(g,graph(atoms)):seen[external,n]+=1
    print(len(count),sum(count.values()),seen)
    if count!=Counter({n:10 for n in pilot}) or seen!=Counter({pair:10 for pair in OVERLAP.items()}):
        raise ValueError('overlap screen')
    with (HERE/'overlap.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(['system','formula','pilot_match','include'])
        for n,(f,_) in candidates.items():
            w.writerow([n,''.join(a+str(k) for a,k in f),OVERLAP.get(n,''),int(n not in OVERLAP)])

if __name__=='__main__':main()
