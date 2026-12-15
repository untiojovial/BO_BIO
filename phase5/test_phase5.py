"""Offline audit. Requires only cached decisions, references and recorded timings."""
import unittest
from itertools import permutations,combinations
import numpy as np
from phase4.audit import answers
from phase4.order import Tree
from .bounds import all_costs
from .cohort import OUT,read
from .constrained import constrained
from .evaluate import Check,labels,audit
from .overhead import floors,minimax_excess
from .plans import ARMS,Lattice,features,menu
from .summary import summarize
from .time_audit import verify


class TestPhase5(unittest.TestCase):
    def test_cohort(self):
        prior = read(OUT/'previous.csv')
        cohort = read(OUT/'cohort.csv')
        self.assertEqual(list(range(500)),[int(r['id']) for r in cohort])
        keep = [r for r in cohort if r['status']=='include']
        self.assertEqual(len(keep),259)
        self.assertEqual(len({r['core'] for r in keep}),259)
        for k in ('core','graph'):
            self.assertFalse({r[k] for r in keep}&{r[k] for r in prior})
        families = {r['family'] for r in prior}
        strict = [r for r in keep if r['family'] not in families]
        self.assertEqual(strict,[r for r in keep if r['old_family']=='0'])
        self.assertEqual((len(strict),len({r['family'] for r in strict})),(32,22))

    def test_independent_replay(self):
        values,items = labels(),features()
        expected = read(OUT/'traces.csv')
        rows = [r for n in (5,7) for r in audit(n,items,values)]
        self.assertEqual([{k:str(v) for k,v in r.items()} for r in rows],expected)
        self.assertEqual(len(rows),518)
        self.assertFalse(any(r['errors'] for r in rows))
        for r,b,h,c in zip(rows,read(OUT/'bounds.csv'),read(OUT/'overhead.csv'),
                           read(OUT/'constrained.csv'),strict=True):
            for record in (b,h,c):
                self.assertEqual((r['id'],r['n']),(int(record['id']),int(record['n'])))
            self.assertTrue(int(b['minimum'])<=r['gp']<=int(b['maximum']))
            self.assertTrue(0<=r['gp']-r['minimum']<=int(h['gp_max']))
            self.assertEqual(c['cap'],h['overhead'])
            self.assertTrue(0<=int(c['calls'])-r['minimum']<=int(c['cap']))

    def test_every_history(self):
        # Different solver and group representation from phase 4, including ties.
        items = features()
        t = Lattice(5)
        with np.load(OUT/'plans5.npz') as data:
            legal,actions = data['legal'],data['actions']
            for j,i in enumerate(data['ids']):
                if i not in (4,20,129,133,255):
                    continue
                x = menu(items[i],5)
                tree = Tree(x)
                table = answers(x)
                _,cost = tree.solve(np.ones(120)/120)
                actual = all_costs(t,actions[j,ARMS.index('uniform')],legal[j])
                np.testing.assert_array_equal(cost,actual)
                for k,idx in enumerate(t.lookup):
                    for h,a in idx.items():
                        winners = set.intersection(*(w for p,w in table.items()
                                                      if tuple(b for b in p if b in h)==h))
                        self.assertEqual(sum(1<<m for m in winners),legal[j,t.offset[k]+a])
                floor = floors(t,legal[j])
                for u,p in enumerate(permutations(range(5))):
                    y = [p.index(a) for a in range(5)]
                    self.assertEqual(floor[u],len(Check(x,y).least()))

    def test_sharp_cap(self):
        # Synthetic full-support prior, no GP code download required.
        from types import SimpleNamespace
        t = Lattice(5)
        x = menu(features()[129],5)
        masks = t.masks(x)
        mass = t.reduce(np.full((120,1),1/120),np.add)
        problem = SimpleNamespace(t=t,legal=masks,mass=mass)
        legal = np.concatenate(masks)
        floor = floors(t,legal)
        cap,plan = minimax_excess(t,legal,floor)
        self.assertEqual(cap,1)
        self.assertEqual((all_costs(t,plan,legal)-floor).max(),cap)
        self.assertFalse(np.isfinite(constrained(problem,floor,0)[0]))
        value,plan = constrained(problem,floor,cap)
        spent = all_costs(t,plan,legal)
        self.assertEqual((spent-floor).max(),cap)
        self.assertAlmostEqual(spent.mean(),value)

    def test_detect_corruption(self):
        x = menu(features()[4],5)
        t = Lattice(5)
        legal = np.concatenate(t.masks(x))
        check = Check(x,list(range(5)))
        with self.assertRaisesRegex(ValueError,'invalid action'):
            check.replay(t,legal,np.zeros(len(legal),int))
        legal[0] = 1
        with self.assertRaisesRegex(ValueError,'certificate mismatch'):
            check.replay(t,legal,None)

    def test_family_weighting(self):
        rows = [r for r in read(OUT/'traces.csv') if r['n']=='5' and r['old']=='0']
        result = list(summarize(5,'strict',rows,[]))
        self.assertAlmostEqual(result[0]['mean'],.496969696969697)
        self.assertAlmostEqual(result[0]['q05'],.4424242424242424)
        self.assertEqual(sum(int(r['gp']) for r in rows),77)
        self.assertTrue(all(r['uniform']==r['gp']==r['minimum'] for r in rows))
        rows[0]['errors'] = 'test'
        self.assertEqual(next(summarize(5,'strict',rows,[]))['success'],0)

    def test_timing(self):
        rows = verify()
        self.assertEqual(len(rows),8)
        self.assertFalse(any(r['error'] for r in rows))
        self.assertEqual([{k:str(v) for k,v in r.items()} for r in rows],read(OUT/'timing.csv'))


if __name__=='__main__':
    unittest.main()
