"""Small-panel Bayesian selection under interval-valued observations."""
from pathlib import Path
import ctypes as ct
from functools import lru_cache
import hashlib,subprocess,tempfile,weakref
import numpy as np
from .data import models
from .external import CACHE,HERE

INF=10**9
STOCHASTIC=('gp','blind','shuffle','direct','kg','info','random')
POLICIES=STOCHASTIC+('degree','rounds')
MAIN=(0,1,3,9)
CASES=[(MAIN,True),((0,1,2,4),True),((0,1,4,16),True),(MAIN,False)]


@lru_cache(maxsize=1)
def library():
    src=HERE/'engine.cpp'
    flags=['g++','-std=c++17','-O3','-shared','-fPIC']
    dst=CACHE/(hashlib.sha256(src.read_bytes()+repr(flags).encode()).hexdigest()[:20]+'.so')
    CACHE.mkdir(exist_ok=True)
    if not dst.exists():
        with tempfile.TemporaryDirectory(dir=CACHE) as d:
            f=Path(d)/'build.so'
            subprocess.run([*flags,str(src),'-o',str(f)],check=True)
            f.replace(dst)
    lib=ct.CDLL(str(dst))
    p,i=ct.c_void_p,ct.c_int
    for name,args,out in [('create',[i,i,p],p),('release',[p],None),('status',[p,p,p,i],i),
                          ('risk',[p,p,p,p],i),('batch',[p,i,p,p,p,p,i,p,p],None)]:
        func=getattr(lib,name)
        func.argtypes=args
        func.restype=out
    return lib


class Solver:
    def __init__(self,orders):
        rows=np.asarray(orders)
        self.m,self.n=rows.shape
        if not (1<=self.n<=10 and 1<=self.m<=16 and np.issubdtype(rows.dtype,np.integer)
                and np.all(np.sort(rows,axis=1)==np.arange(self.n))):
            raise ValueError("Invalid permutations or menu size")
        rows=np.ascontiguousarray(rows,np.int32)
        self.lib=library()
        self.handle=self.lib.create(self.n,self.m,rows.ctypes.data)
        if not self.handle:raise RuntimeError('solver allocation')
        self.close=weakref.finalize(self,self.lib.release,self.handle)

    def bounds(self,lo,hi):
        if len(lo)!=self.n or len(hi)!=self.n or lo[0] or hi[0] or any(
                not -INF<=a<b<=INF for a,b in zip(lo[1:],hi[1:])):
            raise ValueError('invalid integer intervals')
        vector=ct.c_int*self.n
        return vector(*lo),vector(*hi)

    def status(self,lo,hi,limit=256):
        return self.lib.status(self.handle,*self.bounds(lo,hi),limit)

    def risks(self,lo,hi):
        out=(ct.c_int*self.m)()
        self.lib.risk(self.handle,*self.bounds(lo,hi),out)
        return tuple(out)


def leaf_ids(y):
    y=np.asarray(y,dtype=float)
    if not np.all(np.isfinite(y)) or np.ptp(y)>1e6:raise ValueError('reference range')
    return np.rint((y-y[0])*1_000_000).astype(np.int64)//100000


class Oracle:
    def __init__(self,y,prices=MAIN,credit=True):
        self.z=leaf_ids(y)
        if not np.all((self.z>=-5000)&(self.z<5000)):raise ValueError('outside blind support')
        self.prices,self.credit=prices,credit
        self.total=0
        self.levels=[0]*len(y)

    def buy(self,i,k):
        if not (0<=i<len(self.z) and self.levels[i]<k<=3):raise ValueError('invalid purchase')
        if not self.levels[0] and (i,k)!=(0,3):raise ValueError('anchor first')
        fee=self.prices[k]-(self.prices[self.levels[i]] if self.credit else 0)
        self.levels[i]=k
        self.total+=fee
        if not i:return 0,0,fee
        w=1<<(3-k)
        lo=int(self.z[i])//w*w
        return lo,lo+w,fee


@lru_cache(maxsize=1)
def gp():
    module=models()
    kernel=module.StationaryKernel(length_scale=2.,amplitude=0.6,kind='matern52')
    return module.ExactGP(kernel)


class Panel:
    def __init__(self,X):
        self.n,self.m=X.shape
        if not np.isfinite(X).all() or self.n<2:raise ValueError('invalid features')
        orders=np.argsort(X,axis=0,kind='stable').T
        self.s=Solver(orders)
        rank=np.argsort(orders,axis=1).T
        votes=(rank[:,None,:]<rank[None,:,:]).sum(axis=2)
        self.edges=votes*(self.m-votes)
        self.degree=self.edges.sum(axis=1)
        mu=np.median(X,axis=1)
        self.mu=mu[1:]-mu[0]
        _,K=gp().predict_joint(X/np.sqrt(self.m))
        K+=np.eye(self.n)*0.15**2
        self.C=(K-K[:1,:]-K[:,:1]+K[0,0])[1:,1:]
        self.factors=lru_cache(maxsize=256)(self._factor)

    def _factor(self,observed):
        a=np.array(observed,dtype=int)
        b=np.array([i for i in range(self.n-1) if i not in observed],dtype=int)
        prec=np.linalg.inv(self.C[np.ix_(a,a)])
        ba=self.C[np.ix_(b,a)]
        gain=ba@prec
        L=np.linalg.cholesky(self.C[np.ix_(b,b)]-gain@ba.T)
        return a,b,prec,gain,L

    def draw(self,lo,hi,rng,count,kind):
        # Uniform proposal on each observed cell, then exact conditional
        # Gaussian for missing coordinates. Weights are marginal densities.
        low,high=np.asarray(lo[1:]),np.asarray(hi[1:])
        a,b,prec,gain,L=self.factors(tuple(np.nonzero(low!=-INF)[0]))
        uniform=rng.random((count,self.n-1))
        z=np.zeros((count,self.n),np.int32)
        delta=(high[a]-low[a])*uniform[:,a]
        observed=(low[a]+delta)*.1-.5e-6
        z[:,1+a]=low[a]+np.floor(delta).astype(np.int32)
        noise=rng.standard_normal((count,len(b)))
        if kind=='blind':
            z[:,1+b]=np.floor(10000*uniform[:,b]).astype(np.int32)-5000
            weights=np.ones(count)
        else:
            residual=observed-self.mu[a]
            logw=-.5*((residual@prec)*residual).sum(axis=1)
            weights=np.exp(logw-logw.max())
            future=self.mu[b]+residual@gain.T+noise@L.T
            z[:,1+b]=np.floor((future+.5e-6)/.1).astype(np.int32)
        perms=rng.random((count,self.n-1)).argsort(axis=1).astype(np.int32)+1
        shuffle=rng.random((count,len(b))).argsort(axis=1)
        if kind=='shuffle':
            z[:,1+b]=np.take_along_axis(z[:,1+b],shuffle,axis=1)
        return z,weights/weights.sum(),perms

    def choose(self,kind,levels,lo,hi,prices,credit,rng,draws):
        free=[i for i in range(1,self.n) if levels[i]<3]
        if kind in ('random','degree','rounds'):
            active=np.array(hi)[:,None]>=np.array(lo)[None,:]
            degree=(self.edges*active*active.T).sum(axis=1)
            if kind=='random':i=int(rng.choice(free))
            elif kind=='degree':i=min(free,key=lambda x:(-degree[x],levels[x],-self.degree[x],x))
            else:i=min(free,key=lambda x:(levels[x],-self.degree[x],x))
            return i,levels[i]+1,0.,None
        z,w,perms=self.draw(lo,hi,rng,draws,kind)
        plans=np.zeros_like(z)
        scores=np.zeros((self.n,4))
        mode={'gp':0,'blind':0,'shuffle':0,'direct':1,'kg':2,'info':3}[kind]
        lv=np.array(levels,np.int32)
        self.s.lib.batch(self.s.handle,draws,lv.ctypes.data,z.ctypes.data,perms.ctypes.data,
                         w.ctypes.data,mode,plans.ctypes.data,scores.ctypes.data)
        v=np.asarray(prices)
        gap=v[None,:]-v[lv,None]
        cost=gap if credit else np.broadcast_to(v,gap.shape)
        if mode<2:
            saved=np.minimum((v[plans]-v[lv])[:,:,None],gap)
            if not credit:
                saved=((plans[:,:,None]<=np.arange(4))*(plans[:,:,None]>lv[None,:,None])
                       *v[plans][:,:,None])
            scores=(w[:,None,None]*saved).sum(axis=0)
        actions=[(i,k) for i in free for k in range(levels[i]+1,4) if mode!=1 or k==3]
        def priority(t):
            return round(float(scores[t]/cost[t]),12),-cost[t],self.degree[t[0]],-t[0]
        t=max(actions,key=priority)
        return *t,float(scores[t]/cost[t]),float(1/(w@w))


def play(panel,buy,kind,seed,prices,credit,draws=16,proof_limit=256):
    if kind not in POLICIES or draws<1:raise ValueError('invalid policy')
    rng=np.random.default_rng(seed)
    n=panel.n
    levels=[0]*n
    lo,hi=[-INF]*n,[INF]*n
    steps,ess=[],[]
    i,j,score=0,3,0.
    while True:
        lo[i],hi[i],cost=buy(i,j)
        levels[i]=j
        steps.append([i,j,lo[i],hi[i],cost,score])
        decision=panel.s.status(lo,hi,proof_limit)
        if decision!=-2:return steps,decision,ess
        i,j,score,e=panel.choose(kind,levels,lo,hi,prices,credit,rng,draws)
        if e is not None:ess.append(round(e,5))
