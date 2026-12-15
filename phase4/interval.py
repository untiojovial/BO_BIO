"""An actual deferred contraction for closed-shell RI-MP2.

These are bounds on the formula given floating-point orbitals and factors,
not validated error bounds on the SCF solution, on RI, or on real chemistry.
"""
import numpy as np
from .chem import orbitals
from .run import clock, elapsed

PAD = 1e-8  # hartree, numerical guard only


def diagonal_bounds(b,den):
    """Cauchy-Schwarz on the Gram matrix of virtual vectors."""
    norms = np.einsum('ap,ap->a',b,b)
    return float((norms**2/np.diag(den)).sum()),float((np.outer(norms,norms)/den).sum())


def diagonal(b,den):
    j = b@b.T
    return float(((j*j)/den).sum())


def retained(b,occ,vir,omit):
    """Positive magnitude of the retained correlation contributions."""
    vv = vir[:,None]+vir
    total = 0.
    for i,ei in enumerate(occ):
        if i not in omit:
            total += diagonal(b[i],vv-2*ei)
        for j in range(i):
            gij = b[i]@b[j].T
            total += 2*float((gij*(2*gij-gij.T)/(vv-ei-occ[j])).sum())
    return total


class Deferred:
    def __init__(self,num,pos):
        t = clock()
        mp,hf,self.details = orbitals(num,pos)
        self.rhf = elapsed(t)
        t = clock()
        eris = mp.ao2mo()
        if not isinstance(eris.ovL,np.ndarray):
            raise MemoryError('in-core factors required')
        b = eris.ovL.reshape(eris.nocc,eris.nvir,eris.naux)
        occ,vir = mp.split_mo_energy()[1:3]
        self.transform = elapsed(t)
        t = clock()
        self.base = hf-retained(b,occ,vir,{0,1})
        self.missing = {}
        for k in (0,1):
            den = vir[:,None]+vir-2*occ[k]
            low,high = diagonal_bounds(b[k],den)
            self.missing[k] = (low,high,b[k].copy(),den)
        self.last = (-np.inf,np.inf)
        self.history = [self.bounds()]
        self.coarse = elapsed(t)

    def bounds(self):
        low = self.base-sum(p[1] for p in self.missing.values())-PAD
        high = self.base-sum(p[0] for p in self.missing.values())+PAD
        if not self.missing:
            low = high = self.base
        lo,hi = max(self.last[0],low),min(self.last[1],high)
        if not np.isfinite([lo,hi]).all() or lo>hi:
            raise ArithmeticError('empty interval')
        self.last = lo,hi
        return self.last

    def refine(self):
        if not self.missing:
            raise ValueError('already complete')
        k = max(self.missing,key=lambda i:self.missing[i][1]-self.missing[i][0])
        lower,upper,b,den = self.missing.pop(k)
        value = diagonal(b,den)
        if not lower-PAD<=value<=upper+PAD:
            raise ArithmeticError('Cauchy bound')
        self.base -= value
        self.history.append(self.bounds())
        return self.last
