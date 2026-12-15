import itertools
import unittest
from .coupling import bounds


class CouplingTest(unittest.TestCase):
    def test_assignment_against_all_permutations(self):
        for x, y in [([1, 1, 2, 4], [2, 1, 4, 3]), ([0, 0], [0, 0]), ([4, 3], [2, 1])]:
            losses = [sum(a > b for a, b in zip(x, p)) / len(x)
                      for p in itertools.permutations(y)]
            results = bounds(x, y)
            self.assertEqual(results['minimum'], min(losses))
            self.assertEqual(results['maximum'], max(losses))
            self.assertEqual(results['paired'], losses[0])
            self.assertAlmostEqual(results['independent'], sum(losses) / len(losses))
