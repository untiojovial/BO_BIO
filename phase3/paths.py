"""Exact robust selection by deleting edges on infeasible paths.

Integers are grid indices. Closed cells touching at one endpoint permit ties.
No dependency on phase2. A resource limit is an explicit unknown.
"""
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations


class Limit(Exception):
    pass


@dataclass
class Work:
    nodes: int = 0
    states: int = 0
    largest: int = 0
    conflicts: int = 0
    longest: int = 0
    optimistic_prunes: int = 0


def components(edges):
    adj = {}
    for i, j in edges:
        adj.setdefault(i, set()).add(j)
        adj.setdefault(j, set()).add(i)
    while adj:
        stack = [next(iter(adj))]
        part = set()
        while stack:
            u = stack.pop()
            if u in part:
                continue
            part.add(u)
            stack.extend(adj.pop(u) - part)
        yield tuple(sorted(part))


def validate(orders, lo, hi, width):
    n = len(lo)
    if (not n or not orders or len(hi) != n or width < 1 or lo[0] or hi[0]
            or any(int(x) != x for x in (*lo, *hi, width))
            or any(h-l < width for l, h in zip(lo[1:], hi[1:]))
            or any(sorted(a) != list(range(n)) for a in orders)):
        raise ValueError('invalid intervals or rankings')


class Search:
    def __init__(self, orders, lo, hi, width=1, nodes=512, states=50000):
        validate(orders, lo, hi, width)
        self.orders = orders
        self.lo, self.hi = tuple(map(int, lo)), tuple(map(int, hi))
        self.width = (0,) + (int(width),)*(len(lo)-1)
        self.node_limit, self.state_limit = nodes, states
        self.work = Work()
        self.pairs = []
        for a in orders:
            rivals = []
            for b in orders:
                ranks = {item: i for i, item in enumerate(b)}
                edges = frozenset((u,v) for u,v in combinations(a,2) if ranks[u] > ranks[v])
                if not edges:
                    continue
                parts = []
                for part in components(edges):
                    self.work.largest = max(self.work.largest, len(part))
                    index = {u:i for i,u in enumerate(part)}
                    local = [(u,v,index[u],index[v]) for u,v in edges if u in index]
                    parts.append((len(part), local))
                rivals.append((edges, parts))
            self.pairs.append(rivals)

    def minimum(self, n, local, forced):
        # Minimum number of discordances in favour of a in a linear extension.
        must, all_pred = [0]*n, [0]*n
        for u,v,i,j in local:
            all_pred[j] |= 1 << i
            if (u,v) in forced:
                must[j] |= 1 << i

        @lru_cache(None)
        def visit(rem):
            if not rem:
                return 0
            if self.work.states >= self.state_limit:
                raise Limit('states')
            self.work.states += 1
            best = len(local) + 1
            bits = rem
            while bits:
                k = bits & -bits
                bits -= k
                j = k.bit_length()-1
                if must[j] & rem:
                    continue
                # Appending j FIRST earns edges j -> t still in rem.
                gain = (succ[j] & rem).bit_count()
                best = min(best, gain + visit(rem ^ k))
            return best

        succ = [0]*n
        for j, pred in enumerate(all_pred):
            for i in range(n):
                if pred >> i & 1:
                    succ[i] |= 1 << j
        try:
            return visit((1 << n)-1)
        finally:
            visit.cache_clear()

    def passes(self, i, allowed):
        for edges, parts in self.pairs[i]:
            forced = edges & allowed
            if 2*len(forced) >= len(edges):
                continue
            if not forced:
                return False
            score = sum(self.minimum(n, local, forced) for n, local in parts)
            if 2*score < len(edges):
                return False
        return True

    def current(self, i):
        required = {(u,v) for edges,_ in self.pairs[i] for u,v in edges
                    if self.hi[u] < self.lo[v]}
        return self.passes(i, required)

    def schedule(self, i, edges):
        pred = [[] for _ in self.lo]
        for u,v in sorted(edges):
            pred[v].append(u)
        z = list(self.lo)
        parent = {}
        for v in self.orders[i]:
            for u in pred[v]:
                start = z[u]+self.width[u]+1
                if start > z[v]:
                    z[v], parent[v] = start, u
            if z[v]+self.width[v] > self.hi[v]:
                path = []
                while v in parent:
                    path.append((parent[v],v))
                    v = parent[v]
                return None, path
        return tuple(z), []

    def possible(self, i):
        w = self.width
        allowed = frozenset((u,v) for edges,_ in self.pairs[i] for u,v in edges
                            if self.lo[u]+w[u] < self.hi[v]-w[v])
        seen = set()
        todo = [allowed]
        while todo:
            keep = todo.pop()
            if keep in seen:
                continue
            if self.work.nodes >= self.node_limit:
                raise Limit('nodes')
            self.work.nodes += 1
            seen.add(keep)
            if not self.passes(i, keep):
                self.work.optimistic_prunes += 1
                continue
            z, path = self.schedule(i, keep)
            if z is not None:
                return z
            self.work.conflicts += 1
            self.work.longest = max(self.work.longest, len(path))
            # Any feasible subset must omit at least one arc of this path.
            todo.extend(keep - {edge} for edge in path)
        return None

    def classify(self):
        for i in range(len(self.orders)):
            if self.current(i):
                return i
        if any(self.possible(i) is not None for i in range(len(self.orders))):
            return -2
        return -1
