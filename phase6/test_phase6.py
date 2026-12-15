"""Small counterexamples, exhaustive properties and independent regression checks."""
from itertools import product
import unittest
import numpy as np
from phase5.cohort import read
from .radius import (ITEMS,SUBSETS,hitting,compile_rules,bounds,verdict,
                     signature,rankings,all_limits)
from .planner import GapPlan,done_vector
from .verify import direct,incompatible,Independent
from .analysis import ROOT


class ThresholdTests(unittest.TestCase):
    def test_minimal_transversals(self):
        for clauses in ([3,6,5],[1,2,3],[7,10,12,17],[]):
            solutions = [s for s in range(32) if all(s&c for c in clauses)]
            expected = {s for s in solutions if all(t==s or (s&t)!=t for t in solutions)}
            self.assertEqual(expected,set(hitting(clauses)))

    def test_ties_and_closed_endpoints(self):
        p = ITEMS
        rules = compile_rules((p,(1,0,2,3,4),p),0)
        self.assertIsNone(verdict(bounds(rules,{0:3}),1))
        self.assertEqual(verdict(bounds(rules,{0:0,1:2}),1),-1)
        self.assertEqual(verdict(bounds(rules,{0:0,1:3}),1),0)
        self.assertEqual(verdict(bounds(rules,{0:3,1:0}),1),1)
        self.assertEqual(verdict(bounds(compile_rules((p,p,p),0),{}),1000),0)
        self.assertEqual(verdict(bounds(compile_rules((p,(1,0,2,3,4),p),1),{}),99),0)

    def test_obstruction_through_missing_center(self):
        rules = compile_rules((ITEMS,(1,0,2,3,4),(0,2,1,3,4)),0)
        # For method 0, success requires both 0->1 and 1->2. At r=1
        # two strict separations need at least six units between the anchors.
        self.assertEqual(bounds(rules,{0:0,2:5})[0],(-1,0))
        self.assertEqual(bounds(rules,{0:0,2:6})[0],(-1,1))
        self.assertEqual(bounds(rules,{0:0,1:3,2:6})[0],(1,1))

    def test_tiny_lattice_against_all_orders(self):
        rng = np.random.default_rng(41119)
        for k in (0,1,2):
            for _ in range(4):
                x = rng.integers(0,4,(5,3))
                y = rng.integers(-9,10,5).tolist()
                rules = compile_rules(rankings(x),k)
                thresholds = all_limits(rules,y)
                for m in range(3):
                    bad = incompatible(x,m,k)
                    oracle = Independent(bad)
                    for s in SUBSETS:
                        obs = {j:y[j] for j in s}
                        g,p = thresholds[s][m]
                        self.assertEqual(direct(bad,obs),g)
                        oracle.check(obs,2,p>=2)
                        for j in ITEMS:
                            if j not in s:
                                new = thresholds[tuple(sorted(s+(j,)))][m]
                                self.assertLessEqual(g,new[0])
                                self.assertGreaterEqual(p,new[1])

    def test_signature_is_sufficient(self):
        rules = compile_rules((ITEMS,ITEMS[::-1],(2,0,1,4,3)),0)
        table = {}
        for vals in product(range(-4,5),repeat=3):
            y = dict(zip((0,2,4),vals))
            sig = signature(y,1)
            outcome = tuple((g>=1,p>=1) for g,p in bounds(rules,y))
            self.assertEqual(table.setdefault(sig,outcome),outcome)

    def test_empirical_bellman(self):
        rng = np.random.default_rng(606)
        draws = rng.normal(size=(96,5))
        rules = compile_rules((ITEMS,ITEMS[::-1],(1,2,0,4,3)),0)
        for r in (0,50000,500000):
            plan = GapPlan(rules,draws,r)
            y = np.rint(draws*1e6).astype('int64')
            actual = []
            for row in y.tolist():
                obs = {}
                while verdict(bounds(rules,obs),r) is None:
                    j = plan.action(obs)
                    self.assertIn(j,ITEMS)
                    self.assertNotIn(j,obs)
                    obs[int(j)] = row[j]
                actual.append(len(obs))
            self.assertAlmostEqual(plan.mean,np.mean(actual))
            for subset in SUBSETS:
                stops = [verdict(bounds(rules,{j:row[j] for j in subset}),r) is not None
                         for row in y.tolist()]
                np.testing.assert_array_equal(stops,done_vector(rules,subset,y,r))

    def test_joint_uncertainty(self):
        from .precision import joint,possible,LOSS
        x = np.array([[0,1,1],[0,1.005,2],[1,0,3],[2,2,4],[3,3,5]])
        y = [0,0,3000000,4000000,5000000]
        all_orders = [possible(col,.02) for col in x.T]
        expected = [0,0,0]
        for ref in possible(y,100000):
            for methods in product(*all_orders):
                loss = [int(LOSS[ref,j]) for j in methods]
                expected = [max(u,v-min(loss)) for u,v in zip(expected,loss)]
        out = joint(x,y,.01)
        self.assertEqual(expected,[out[f'loss{j}'] for j in range(3)])

    def test_live_and_alternative(self):
        from .secondary import calculate
        from tempfile import TemporaryDirectory
        from pathlib import Path
        import shutil
        with TemporaryDirectory() as temp:
            path = Path(temp)
            for name in ('traces.csv','panels.csv'):
                shutil.copy(ROOT/name,path/name)
            calculate(ROOT,path)
            for name in ('pairs.csv','alternative.csv','graphs.csv'):
                self.assertEqual((path/name).read_bytes(),(ROOT/name).read_bytes())
        part = [r for r in read(ROOT/'alternative.csv') if r['k']=='0']
        self.assertEqual(len(part),12)
        self.assertEqual(sum(r['new']!='0' for r in part),11)

    def test_primary(self):
        block = [a for a in read(ROOT/'summary.csv') if a['source']=='acyclic' and a['r']=='50000']
        self.assertEqual([(a['k'],a['covered'],a['gp'],a['floor']) for a in block],
                         [('0','7','33','33'),('1','11','25','23')])
        self.assertEqual(len(read(ROOT/'traces.csv')),2800)
        self.assertEqual(sum(int(a['threshold_pairs']) for a in read(ROOT/'verification.csv')),7680)

    def test_invalid_certificates(self):
        with self.assertRaises(ValueError):
            compile_rules((ITEMS,ITEMS,ITEMS),-1)
        with self.assertRaises(ValueError):
            bounds((),{1:0.1})
        with self.assertRaises(ValueError):
            verdict((),-1)


if __name__=='__main__':
    unittest.main()
