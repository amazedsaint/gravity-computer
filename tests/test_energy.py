from math import inf, nan, prod, sqrt
import random
import unittest

from gravity_computer.energy import coefficient, energy_unit, gain_bound, unity_floor


class EnergyBounds(unittest.TestCase):
    def test_units_and_domain(self):
        self.assertAlmostEqual(energy_unit()/1e49, 6.3325, places=4)
        self.assertEqual(energy_unit(1800)*2, energy_unit())
        for r in (0, -1, nan, inf, .001001):
            with self.assertRaises(ValueError):
                coefficient(r)
        with self.assertRaises(ValueError):
            coefficient(1.001e-7, link=True)
        for e in (nan, -1., inf):
            with self.assertRaises(ValueError):
                gain_bound(1e-4, e)
        self.assertEqual(gain_bound(.001, 0), 0)
        with self.assertRaises(ArithmeticError):
            coefficient(1e-50)
        self.assertAlmostEqual(unity_floor(1e-50)/unity_floor(8e-50), 128)

    def test_scaling_and_inverse(self):
        for link in (True, False):
            r = 1e-7 if link else .001
            k = unity_floor(r, link=link)
            self.assertAlmostEqual(gain_bound(r, k, link=link), 1)
            self.assertAlmostEqual(unity_floor(r/8, link=link)/k, 128)
            self.assertAlmostEqual(gain_bound(r, 4*k, link=link), 8 if link else 64)
            self.assertAlmostEqual(k/(1e64 if link else 1e51),
                                   6.4672515 if link else 2.2852144, places=6)

    def test_optimal_pump_division(self):
        rng = random.Random(25)
        for link in (True, False):
            r = 1e-7
            max_gain = gain_bound(r, energy_unit(), link=link)
            best = [1/6]*6 if link else [1/12]*6+[1/6]*3
            for i in range(300):
                pumps = best if i == 0 else [rng.random() for _ in best]
                pumps = [p/sum(pumps) for p in pumps]
                gains = [coefficient(r, link=link)*sqrt(prod(pumps[j:j+3]+pumps[6:]))
                         for j in (0, 3)]
                ratio = min(gains)/max_gain
                self.assertLessEqual(ratio, 1+1e-12)
                if i == 0:
                    self.assertAlmostEqual(ratio, 1)
