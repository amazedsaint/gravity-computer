import unittest
from fractions import Fraction as Q
from itertools import product
from math import inf, nan

from gravity_computer.coherent import Paths, extremal_paths, fork, port, worst_error


class CoherentTests(unittest.TestCase):
    def test_clean_forks(self):
        def target(x, y):
            return 1 if x == y == -1 else -1
        for a, b, c, d in product((1, -1), repeat=4):
            x, y = fork(a, b)
            t = target(a, b)
            self.assertEqual((x, y), (t, t))
            self.assertEqual((port(x, c), port(y, d)), (target(t, c), target(t, d)))

    def test_two_components_contract(self):
        for a, b in product((1, -1), repeat=2):
            for step in (1.e-4, 1.e-4j):
                self.assertLess(abs(port(a+step, b)-port(a, b)), 2.e-8)

    def test_sharp_and_transition(self):
        r = Q(1, 10)
        for i in (0, 75, 76, 100):
            drift = Q(i, 10000)
            paths = extremal_paths(drift)
            self.assertEqual(paths.drift, drift)
            a, b = fork(-1-r, -1-r, paths, Paths())
            self.assertEqual(1-a, worst_error(r, drift))
            self.assertAlmostEqual(1-b, float(worst_error(r, Q(0))))
            self.assertEqual(1-a <= r, i <= 75)

    def test_reject_invalid_measurements(self):
        for val in (inf, nan, -1):
            with self.assertRaises(ValueError):
                worst_error(.1, val)
        with self.assertRaises(ValueError):
            Paths((1, 2))
        with self.assertRaises(ValueError):
            Paths(restore=(1, nan, 1))
        with self.assertRaises(ValueError):
            port(1, nan)
