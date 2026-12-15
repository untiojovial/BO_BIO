import itertools as it
import unittest
import numpy as np
from .paths import Search, Limit
from .smt import Check, Unknown
from .bayes import Grid, MODELS
from .audit import all_stops, leaves, value
from .frontier import witnesses
from .robust import game
from phase2.test_research import brute


class PathTests(unittest.TestCase):
    def compare(self,orders,l,h):
        risk,possible = brute(orders,l,h)
        s = Search(orders,l,h)
        for i,r in enumerate(risk):
            self.assertEqual(s.current(i),r==0)
            z = s.possible(i)
            self.assertEqual(z is not None,i in possible)
            if z is not None:
                end = (0,)+tuple(t+1 for t in z[1:])
                self.assertEqual(brute(orders,z,end)[0][i],0)

    def test_exhaustive_menus(self):
        cells = ((-2,-1),(-1,0),(0,1),(1,2),(-2,0),(0,2),(-2,2))
        for orders in it.product(it.permutations(range(3)),repeat=2):
            for (a,b),(c,d) in it.product(cells,repeat=2):
                self.compare(orders,(0,a,c),(0,b,d))

    def test_larger_menus(self):
        import random
        rng = random.Random(31774)
        for n in (4,5,6):
            for _ in range(30):
                orders = [rng.sample(range(n),n) for _ in range(4)]
                l = (0,)+tuple(rng.randrange(-3,4) for _ in range(n-1))
                h = (0,)+tuple(v+rng.randrange(1,4) for v in l[1:])
                self.compare(orders,l,h)

    def test_strict_path(self):
        a = [(0,1,2,3),(0,2,1,3),(0,1,3,2)]
        for h,ok in ((4,False),(5,True)):
            args = a,[0,0,0,0],[0,h,h,h]
            s = Search(*args)
            self.assertEqual(s.possible(0) is not None,ok)
            self.assertEqual(Check(*args).possible(0) is not None,ok)
            if not ok:
                self.assertGreater(s.work.conflicts,0)

    def test_limits(self):
        a = [(0,1,2),(0,2,1)]
        with self.assertRaises(Limit):
            Search(a,[0,0,0],[0,4,4],nodes=0).classify()
        with self.assertRaises(Unknown):
            Check(a,[0,0,0],[0,4,4],cut_limit=0).classify()
        with self.assertRaises(ValueError):
            Search(a,[0,0,0],[0,4,0])

    def test_frontier(self):
        orders = np.array([[4,3,0,1,2],[0,4,3,2,1],[0,4,1,3,2]])
        x = np.argsort(orders).T
        f = witnesses(x,[-4,-4,-4,0])
        self.assertEqual(sorted(a['counts'] for a in f),[(4,2,2),(4,3,1)])
        for a in f:
            w = [2**(3-k) for k in a['levels'][1:]]
            l = [0,-4,-4,-4,-4 if w[-1]==8 else 0]
            h = [0]+[x+y for x,y in zip(l[1:],w)]
            self.assertEqual(Check(orders.tolist(),l,h).classify(),a['decision'])


class PlanTests(unittest.TestCase):
    def test_small_grid(self):
        x = np.array([[0.,0.],[-1.,1.],[1.,-1.]])
        g = Grid(x)
        stop = all_stops(g,leaves(x,g.worlds))
        for fee in (0,2):
            costs = g.costs(fee)
            foresight = g.hindsight(costs)
            for name in MODELS:
                p = g.laws[name]
                policy,bounds = g.plan(costs,p,foresight)
                paid,_ = g.evaluate(costs,policy,fee)
                self.assertTrue(np.all(paid>=foresight[g.start]+9+fee))
                self.assertAlmostEqual(paid[2]@p,value(stop,p,fee))
                self.assertAlmostEqual(paid[2]@p,bounds[2]+9+fee)
                self.assertEqual(sorted(bounds),bounds)
                for s,plan in policy.items():
                    for group in np.unique(g.groups[s]):
                        self.assertTrue((np.ptp(plan[:,g.groups[s]==group],axis=1)==0).all())

    def test_minimax(self):
        a,b = game(np.array([[0.,2.],[1.,0.]]))
        np.testing.assert_allclose(a,[1/3,2/3])
        np.testing.assert_allclose(b,[2/3,1/3])
