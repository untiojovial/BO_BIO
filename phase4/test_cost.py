import unittest
from functools import lru_cache
from itertools import permutations
from copy import deepcopy
import numpy as np
from .audit import load, answers, primary, secondary, common
from .chem import geometries, orbitals, total, SMILES
from .interval import diagonal, diagonal_bounds, retained
from .order import ALL, Tree, law, prepare
from .sensitivity import any_world_floor


def direct_value(table,prob):
    weight = dict(zip(ALL,prob,strict=True))
    @lru_cache(None)
    def cost(seen):
        orders = [t for t in table if tuple(i for i in t if i in seen)==seen]
        if set.intersection(*(table[t] for t in orders)):
            return 0.
        return sum(weight[t] for t in orders)+min(
            sum(cost(seen[:j]+(i,)+seen[j:]) for j in range(len(seen)+1))
            for i in set(range(5))-set(seen))
    return cost(())


class TestPhaseFour(unittest.TestCase):
    def test_bellman(self):
        rng = np.random.default_rng(411)
        for _ in range(4):
            x = rng.normal(size=(5,3))
            tree = Tree(x)
            table = answers(x)
            for p in law(x,12):
                strategy,counts = tree.solve(p)
                self.assertAlmostEqual(counts@p,direct_value(table,p),places=9)
                for t,n in zip(ALL,counts,strict=True):
                    obs = {}
                    while True:
                        verdict,i = tree.choose(obs,strategy)
                        if i is None:
                            break
                        self.assertNotIn(i,obs)
                        self.assertFalse(common(table,obs))
                        obs[i] = t.index(i)
                    self.assertEqual(len(obs),n)
                    self.assertIn(verdict,common(table,obs))

    def test_unanimity_and_swap(self):
        x = np.tile(np.arange(5.)[:,None],(1,3))
        t = Tree(x)
        self.assertEqual(t.choose({},None),(0,None))
        x[2,0],x[3,0] = x[3,0],x[2,0]
        floor,always = any_world_floor(answers(x))
        self.assertEqual(set(floor.values()),{2})
        self.assertTrue(always)
        t = Tree(x)
        self.assertEqual(t.choose({2:2.,3:2.},None),(1,None))

    def test_game(self):
        r = load()[1]['robust']
        x = np.array(r['x'])
        _,_,g = prepare(x,11,'robust')
        matrix = np.array(g['risks'][:-1])-np.array(g['matched'])
        self.assertAlmostEqual(max(np.array(g['probabilities'])@matrix),g['upper'])
        self.assertLessEqual(g['upper']-g['lower'],.001)
        self.assertAlmostEqual(direct_value(answers(x),np.array(g['adversary'])@law(x,11))-
                               np.dot(g['matched'],g['adversary']),g['lower'])

    def test_mp2_bounds(self):
        rng = np.random.default_rng(416)
        for _ in range(50):
            b = rng.normal(size=(4,7,12))
            occ,vir = -rng.random(4),rng.random(7)
            all_pairs = 0.
            for i,j in np.ndindex(4,4):
                J = b[i]@b[j].T
                den = vir[:,None]+vir-occ[i]-occ[j]
                all_pairs += float((J*(2*J-J.T)/den).sum())
            remainder = retained(b,occ,vir,{0,1})
            for i in (0,1):
                den = vir[:,None]+vir-2*occ[i]
                l,h = diagonal_bounds(b[i],den)
                v = diagonal(b[i],den)
                self.assertLessEqual(l,v)
                self.assertLessEqual(v,h)
                remainder += v
            self.assertAlmostEqual(remainder,all_pairs,places=8)

    def test_physical_reference(self):
        n,xyz,_,_,_ = geometries(7)
        p,h,_ = orbitals(n,xyz[0])
        val = total(p,h)
        item = load()[7]['full']['steps'][0]
        self.assertEqual(item['i'],0)
        self.assertAlmostEqual(val,item['energy'],places=7)

    def test_tampering(self):
        b = load()[1]
        table = answers(b['full']['x'])
        y = {s['i']:s['energy'] for s in b['full']['steps']}
        r = deepcopy(b['robust'])
        r['steps'].pop()
        with self.assertRaises(ValueError):
            primary(r,table,y)
        s = deepcopy(b['staged'])
        next(iter(s['sensors'].values()))['history'][1][0] -= 1
        with self.assertRaises(ValueError):
            secondary(s,table,y)

    def test_balanced(self):
        from .run import schedule
        order = list(schedule())
        self.assertEqual(sorted(j for j,_ in order),list(range(len(SMILES))))
        for pos in range(5):
            for method in order[0][1]:
                self.assertEqual(sum(a[pos]==method for j,a in order),4)
