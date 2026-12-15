"""Sharp positive and impossibility thresholds for integer-centred closed boxes.

No reference input at compilation. Only queried centres may be passed to bounds().
"""
from itertools import combinations, permutations
from functools import lru_cache

N = 5
ITEMS = tuple(range(N))
WORLDS = tuple(permutations(ITEMS))
PAIRS = tuple(combinations(ITEMS,2))
SUBSETS = tuple(s for k in range(N+1) for s in combinations(ITEMS,k))
INF = float('inf')


def rankings(x):
    return tuple(tuple(sorted(ITEMS,key=lambda i:(x[i][j],i))) for j in range(3))


def minimal(candidates):
    keep = []
    for c in sorted(set(candidates),key=lambda v:(v.bit_count(),v)):
        if not any((d & c)==d for d in keep):
            keep.append(c)
    return keep


def hitting(clauses):
    # Minimal transversals, using one bit for each candidate-oriented edge.
    sets = [0]
    for c in minimal(clauses):
        sets = minimal(a if c&a else a|b for a in sets for b in
                       ([0] if c&a else [1<<j for j in range(len(PAIRS)) if (c>>j)&1]))
    return sets


def closure(order,edges):
    # All selected edges follow the candidate. Keep the longest path per pair.
    lengths = {}
    for u,v in combinations(order,2):
        best = int((u,v) in edges)
        for t in order:
            if (u,t) in lengths and (t,v) in edges:
                best = max(best,lengths[u,t]+1)
        if best:
            lengths[u,v] = best
    return tuple((u,v,d) for (u,v),d in lengths.items())


@lru_cache(None)
def compile_rules(orders,slack):
    if slack<0 or any(tuple(sorted(o))!=ITEMS for o in orders):
        raise ValueError('bad loss tolerance or permutation')
    rules = []
    for a in orders:
        edges = [(u,v) for u,v in combinations(a,2) if any(b.index(u)>b.index(v) for b in orders)]
        clauses = []
        for b in orders:
            disagree = [j for j,(u,v) in enumerate(edges) if b.index(u)>b.index(v)]
            for w in WORLDS:
                reverse = [j for j in disagree if w.index(edges[j][0])>w.index(edges[j][1])]
                if 2*len(reverse)-len(disagree)>slack:
                    clauses.append(sum(1<<j for j in reverse))
        terms = []
        for mask in hitting(clauses):
            arcs = tuple(e for j,e in enumerate(edges) if mask>>j&1)
            terms.append((arcs,closure(a,arcs)))
        if not terms:
            raise ValueError('no certificate even under the candidate order')
        rules.append(tuple(terms))
    return tuple(rules)


def bounds(rules,observed):
    """For each method, largest radius guaranteed now and attainable eventually.

    -1 denotes no nonnegative radius, +infinity means any finite radius.
    Required centre separation for a path of d edges is d*(2r+1).
    """
    if any(type(y) is not int or i not in ITEMS for i,y in observed.items()):
        raise ValueError('integer centre and valid item required')
    result = []
    for terms in rules:
        guaranteed = possible = -1
        for edges,paths in terms:
            g = min((((observed[v]-observed[u])-1)//2
                      if u in observed and v in observed else -1 for u,v in edges),default=INF)
            p = min((((observed[v]-observed[u])//d-1)//2 for u,v,d in paths
                     if u in observed and v in observed),default=INF)
            guaranteed = max(guaranteed,g)
            possible = max(possible,p)
        if guaranteed>possible:
            raise ArithmeticError('inverted thresholds')
        result.append((guaranteed,possible))
    return tuple(result)


def verdict(limits,radius):
    if type(radius) is not int or radius<0:
        raise ValueError('invalid integer radius')
    for j,(g,_) in enumerate(limits):
        if g>=radius:
            return j
    return -1 if all(p<radius for _,p in limits) else None


def signature(y,radius):
    # Finite sufficient feedback for both thresholds at a fixed radius.
    return tuple(min(N-1,abs(y[v]-y[u])//(2*radius+1))*(1 if y[v]>=y[u] else -1)
                 for u,v in PAIRS if u in y and v in y)


def all_limits(rules,y):
    return {s:bounds(rules,{j:y[j] for j in s}) for s in SUBSETS}
