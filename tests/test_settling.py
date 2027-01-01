import unittest
from math import exp

from gravity_computer.settling import margins, response, target


class SettlingTests(unittest.TestCase):
    def test_static_and_sampled(self):
        for sign in (-1, 1):
            for i in range(90, 111):
                f = sign*i/100
                self.assertAlmostEqual(1-sign*target(f), (f-sign)**2/(1+f*f))
                values = [sign*response(f, n/10) for n in range(51)]
                self.assertEqual(values, sorted(values))
                self.assertLess(1-values[-1], .0056)
                self.assertLessEqual(sign*target(f)-values[-1], 1.5*exp(-10))

    def test_margins(self):
        self.assertTrue(all(x > 0 for x in margins()))
        self.assertLess(margins(delay=.1)[1], 0)
        with self.assertRaises(ValueError):
            margins(delay=-.01)
        with self.assertRaises(ValueError):
            response(1., 1., ratio=1)
