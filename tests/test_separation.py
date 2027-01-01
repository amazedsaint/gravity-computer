"""Finite receiver geometry, exact ambiguity and gain/curvature screens."""
from fractions import Fraction as Q
from itertools import product
import math
import unittest

from gravity_computer.separation import separation_bounds


def gram(*rows):
    return [[sum(x*y for x,y in zip(a,b)) for b in rows] for a in rows]


def line(*x):
    return gram(*[(v,) for v in x])


class SeparationTests(unittest.TestCase):
    def test_same_label_coincidences_and_opposite_collision(self):
        good = separation_bounds(line(-1,-1,-1,1), tolerance=0)
        self.assertEqual(good.closest, "00")
        self.assertEqual((good.distance,good.critical_radius,good.min_gain),(2,1,1))
        bad = separation_bounds(line(-1,-1,1,1))
        self.assertFalse(bad.possible)
        self.assertEqual(bad.closest,"10")
        self.assertIsNone(bad.min_gain)
        with self.assertRaises(ValueError):
            bad.decode_distance(0)

    def test_exact_tangency_and_almost_touching(self):
        g = line(0,0,0,2)
        for r in (1,2):
            self.assertFalse(separation_bounds(g,r).possible)
        margin = Q(1,10**60)
        almost = separation_bounds(g,1-margin,0)
        self.assertTrue(almost.possible)
        self.assertEqual(almost.min_gain,1.e60)
        self.assertEqual(almost.decode_distance(1),0)
        self.assertEqual(almost.decode_distance(1-margin),1)
        self.assertEqual(almost.decode_distance(1+margin),-1)

    def test_ramp_attains_gain_in_two_dimensions(self):
        # The closest opposite centers are 01 and 11, distance five.
        g = gram((6,0),(3,4),(-4,-5),(0,0))
        result = separation_bounds(g,1,Q(1,4))
        self.assertEqual(result.closest,"01")
        self.assertEqual(result.min_gain,.5)
        f = result.decode_distance
        self.assertEqual(f(1)-f(4),3*result.min_gain)
        for u,v in product(range(-7,8),repeat=2):
            s = math.hypot(u,v)
            if s <= 1:
                self.assertEqual(f(s),.75)
            if any(math.hypot(u-x,v-y)<=1 for x,y in ((6,0),(3,4),(-4,-5))):
                self.assertEqual(f(s),-.75)
            self.assertLessEqual(abs(f(s)-f(math.hypot(u+1,v))),result.min_gain+1e-15)

    def test_translation_invariance(self):
        rows = [(1,1),(2,-2),(-1,4),(0,0)]
        shifted = [(x+10**35,y-10**40) for x,y in rows]
        self.assertEqual(separation_bounds(gram(*rows)),separation_bounds(gram(*shifted)))

    def test_affine_noise_boundary(self):
        target = line(-1,-1,-1,1)
        b = separation_bounds(target,Q(1,8),Q(1,8))
        self.assertEqual((b.first,b.second,b.mixed),(.5,.5,.5))
        self.assertEqual(b.affine_radius_limit,.125)
        self.assertEqual(b.min_affine_gain,1)
        beyond = separation_bounds(target,Q(1,8)+Q(1,10**25),Q(1,8))
        self.assertTrue(beyond.possible)
        self.assertIsNone(beyond.min_affine_gain)

    def test_separate_affine_mixed_constraint(self):
        g = line(-5,0,0,3)
        b = separation_bounds(g,0,Q(1,8))
        self.assertEqual((b.distance,b.mixed), (3,.5))
        self.assertEqual(b.affine_radius_limit,.125)
        self.assertEqual(b.min_affine_gain,.75)
        self.assertIsNone(separation_bounds(g,Q(1,6),Q(1,8)).min_affine_gain)

    def test_sharp_smooth_contrast_for_additive_data(self):
        g = line(-2,0,0,2)
        b = separation_bounds(g,0,0)
        self.assertEqual((b.first,b.second,b.mixed),(1,1,0))
        self.assertIsNone(b.min_affine_gain)
        # F(x)=x²/4+x/2−1, L=1.5 on [-2,2], H=.5.
        self.assertEqual([x*x/4+x/2-1 for x in (-2,0,0,2)],[-1,-1,-1,1])
        self.assertEqual(b.min_curvature(1.5),.5)
        self.assertEqual(separation_bounds(g,tolerance=.5).min_affine_gain,.5)

    def test_radius_can_remove_the_entire_mixed_component(self):
        g = line(-5,0,0,3)
        b = separation_bounds(g,.5,0)
        self.assertTrue(b.possible)
        self.assertEqual(b.min_curvature(10**6),.125)
        self.assertEqual(separation_bounds(g,0,0).min_curvature(1),0)
        self.assertIsNone(separation_bounds(line(3,-3,-1,1),0,0).min_curvature(0))

    def test_bad_inputs(self):
        g = line(-1,-1,-1,1)
        asymmetric = line(-1,-1,-1,1)
        asymmetric[0][1] = 0
        bad_pivot = gram((0,),(1,),(1,),(1,))
        bad_pivot[0][1] = bad_pivot[1][0] = 1
        for invalid in ([], g[:3], asymmetric, bad_pivot, [[math.nan]*4]*4,
                        [[1 if i==j else -1 for j in range(4)] for i in range(4)]):
            with self.assertRaises(ValueError):
                separation_bounds(invalid)
        for r,t in ((-1,0),(0,-1),(0,1),(math.inf,0),(0,False)):
            with self.assertRaises(ValueError):
                separation_bounds(g,r,t)
        b = separation_bounds(g)
        for bad in (-1,math.nan,True):
            with self.assertRaises(ValueError):
                b.min_curvature(bad)
            with self.assertRaises(ValueError):
                b.decode_distance(bad)


if __name__ == "__main__":
    unittest.main()
