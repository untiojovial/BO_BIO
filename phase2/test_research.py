"""Brute-force tests independent of all interval recurrences."""
from functools import lru_cache
import itertools as it
import hashlib,unittest,random
import numpy as np
from .policy import Solver,Panel,Oracle,play,POLICIES,MAIN,INF,leaf_ids
from .audit import pred,can_win,winners,prepare,check_trace
from .external import load_candidates,HERE
from .freeze import check


@lru_cache(maxsize=16384)
def feasible(lo,hi):
    def ok(t):
        value=min(lo)
        for i in t:
            value=max(value,lo[i])
            if value>hi[i]:return False
        return True
    return tuple(t for t in it.permutations(range(len(lo))) if ok(t))


def brute(orders,lo,hi):
    scores={}
    for t in feasible(lo,hi):
        rank={v:i for i,v in enumerate(t)}
        loss=[sum(rank[u]>rank[v] for u,v in it.combinations(a,2)) for a in orders]
        scores[t]=tuple(d-min(loss) for d in loss)
    risk=tuple(map(max,zip(*scores.values())))
    possible=set()
    for z in it.product(*(range(a,b) for a,b in zip(lo[1:],hi[1:]))):
        orders_here=feasible((0,*z),(0,*(v+1 for v in z)))
        r=tuple(map(max,zip(*(scores[t] for t in orders_here))))
        possible.update(i for i,v in enumerate(r) if v==0)
    return risk,possible


class DecisionTests(unittest.TestCase):
    def compare(self,orders,lo,hi):
        s=Solver(orders)
        risk,possible=brute(orders,lo,hi)
        expected=risk.index(0) if 0 in risk else (-2 if possible else -1)
        self.assertEqual(s.risks(lo,hi),risk)
        self.assertEqual(s.status(lo,hi,-1),expected)
        self.assertIn(s.status(lo,hi,1),(expected,-2))
        menu=list(map(pred,orders))
        self.assertEqual(winners(menu,lo,hi),tuple(i for i,r in enumerate(risk) if r==0))
        for i,a in enumerate(menu):
            self.assertEqual(can_win(a,menu,lo,hi,[4096]),i in possible)

    def test_all_triples(self):
        cells=((-2,-1),(-1,0),(0,1),(1,2),(-2,0),(0,2),(-2,2))
        for orders in it.product(it.permutations(range(3)),repeat=2):
            for (a,b),(c,d) in it.product(cells,repeat=2):
                self.compare(orders,(0,a,c),(0,b,d))

    def test_menus(self):
        rng=random.Random(42631)
        for n in range(1,8):
            for _ in range(30 if n<7 else 8):
                orders=[rng.sample(range(n),n) for j in range(rng.randint(1,6))]
                lo=(0,*(rng.randrange(-3,4) for j in range(n-1)))
                hi=(0,*(x+rng.choice((1,1,2,2,3)) for x in lo[1:]))
                self.compare(orders,lo,hi)

    def test_early_impossibility(self):
        s=Solver(((0,1,2),(0,2,1)))
        self.assertEqual(s.status([0,2,2],[0,4,4]),-1)
        self.assertEqual(s.status([0,2,2],[0,4,4],0),-2)
        self.assertEqual(s.status([0,0,0],[0,4,4]),-2)
        self.assertEqual(s.status([0,0,2],[0,1,4]),0)

    def test_bad_permutation(self):
        with self.assertRaises(ValueError):Solver(((1,1),))

    def test_nesting(self):
        for price in (True,False):
            o=Oracle(np.array([0.,-.1]),MAIN,price)
            self.assertEqual(o.buy(0,3),(0,0,9))
            self.assertEqual(o.buy(1,1),(-4,0,1))
            self.assertEqual(o.buy(1,3),(-1,0,8 if price else 9))
            with self.assertRaises(ValueError):o.buy(1,2)
        np.testing.assert_array_equal(leaf_ids([5,4.999998,4.9000001,5.1]),[0,-1,-1,1])

    def test_draws_and_labels(self):
        p=Panel(np.array([[0,1],[1,0],[2,3],[3,2]],float))
        args=([0,-2,-INF,-INF],[0,0,INF,INF])
        z,w,perms=p.draw(*args,np.random.default_rng(42),64,'gp')
        q,v,other=p.draw(*args,np.random.default_rng(42),64,'shuffle')
        np.testing.assert_array_equal(z[:,1],q[:,1])
        np.testing.assert_array_equal(np.sort(z[:,2:]),np.sort(q[:,2:]))
        self.assertTrue(np.all((-2<=z[:,1])&(z[:,1]<0)))
        np.testing.assert_array_equal(w,v)
        np.testing.assert_array_equal(perms,other)
        self.assertAlmostEqual(w.sum(),1)

    def test_policies_and_tamper(self):
        X=np.array([[0,0,0],[1,3,2],[2,2,3],[3,1,1]],float)
        y=np.array([0.,.31,.32,.49])
        table=prepare(X,y)
        for k in POLICIES:
            for credit in [True,False]:
                o=Oracle(y,MAIN,credit)
                steps,d,_=play(Panel(X),o.buy,k,123,MAIN,credit)
                r=dict(prices=MAIN,credit=credit,xhash=table['hash'],cost=o.total,steps=steps,decision=d)
                check_trace(r,table)
                steps[-1][4]+=1
                with self.assertRaises(ValueError):check_trace(r,table)

    def test_frozen_inputs(self):
        check()
        self.assertEqual(hashlib.sha256((HERE/'external_candidates.csv').read_bytes()).hexdigest(),
                         'ac20e7e7f2cb271ac6ff1407c4f6ffef3868787e07d3a0de7a6960727f0c0705')
        self.assertEqual(len(load_candidates()),32)
