"""Independent SMT checker. No disagreement reduction or subset DP."""
from itertools import combinations
import z3


class Unknown(Exception):
    pass


def solver():
    s = z3.SolverFor('QF_LIA')
    s.set(rlimit=250000, random_seed=0)
    return s


def sat(s):
    answer = s.check()
    if answer == z3.unknown:
        raise Unknown(s.reason_unknown())
    return answer == z3.sat


class Check:
    def __init__(self, orders, lo, hi, width=1, cut_limit=100):
        self.n = n = len(lo)
        self.lo, self.hi = lo, hi
        self.width = [0]+[width]*(n-1)
        self.rank = r = z3.IntVector('rank',n)
        self.loss = [z3.Sum([z3.If(r[u] > r[v],1,0)
                             for u,v in combinations(a,2)]) for a in orders]
        self.base = [z3.Distinct(r)]+[z3.And(x>=0,x<n) for x in r]
        self.cuts = 0
        self.cut_limit = cut_limit

    def adversary(self, i, lo, hi):
        s = solver()
        s.add(*self.base)
        s.add(z3.Or([v < self.loss[i] for v in self.loss]))
        for u in range(self.n):
            for v in range(self.n):
                if hi[u] < lo[v]:
                    s.add(self.rank[u] < self.rank[v])
        if sat(s):
            m = s.model()
            return sorted(range(self.n), key=lambda j:m.eval(self.rank[j]).as_long())
        return None

    def current(self, i):
        return self.adversary(i, self.lo, self.hi) is None

    def possible(self, i):
        z = z3.IntVector('origin', self.n)
        s = solver()
        for x,l,h,w in zip(z,self.lo,self.hi,self.width,strict=True):
            s.add(l <= x, x+w <= h)
        for _ in range(self.cut_limit):
            if not sat(s):
                return None
            model = s.model()
            lo = [model.eval(x).as_long() for x in z]
            hi = [x+w for x,w in zip(lo,self.width)]
            bad = self.adversary(i,lo,hi)
            if bad is None:
                return tuple(lo)
            # All and only refinements that exclude this whole permutation.
            s.add(z3.Or([z[u] > z[v]+self.width[v] for u,v in combinations(bad,2)]))
            self.cuts += 1
        raise Unknown('order cuts')

    def classify(self):
        for i in range(len(self.loss)):
            if self.current(i):
                return i
        return -2 if any(self.possible(i) is not None for i in range(len(self.loss))) else -1
