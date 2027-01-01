"""Four-support causal geometry, exact thresholds and uncertainty checks."""
from fractions import Fraction as Q
from itertools import product
import math
import unittest

from gravity_computer.timing import (flat_contact, flat_sphere_reachable, flip_bound,
                                     timing_bounds, walsh_contrast)


class TimingTests(unittest.TestCase):
    def test_sharp_flat_ball_time(self):
        for d in (Q(3, 4), 1, Q(5, 4), 2):
            contact = flat_contact(d)
            self.assertEqual(contact, max(Q(1, 2), d-Q(1, 2)))
            self.assertTrue(flat_sphere_reachable(d, 0, contact))
            before = contact - Q(1, 10**30)
            self.assertFalse(flat_sphere_reachable(d, 0, before))
            self.assertTrue(timing_bounds(d, [(before, 1, 1, 1, 1)]).excluded)
            for radius in (0, Q(3, 8), 4):
                result = timing_bounds(d, [(contact, 1, 1, 1, 1)], radius)
                self.assertEqual(result.earliest, contact)
                self.assertEqual(result.closest_sq, 0)
                self.assertFalse(result.excluded)

    def test_sphere_requires_a_common_point(self):
        # A 3-4-5 triangle scaled by 3/8 gives a data-limited contact.
        self.assertFalse(flat_sphere_reachable(Q(3, 4), Q(9, 8), Q(7, 8)-Q(1, 10**20)))
        self.assertTrue(flat_sphere_reachable(Q(3, 4), Q(9, 8), Q(7, 8)))
        # Pump-limited contact with D=2 and transverse radius 1.5.
        self.assertFalse(flat_sphere_reachable(2, 1.5, Q(19, 10)))
        self.assertTrue(flat_sphere_reachable(2, 1.5, 2))

    def test_offset_scales_length_only(self):
        slab = [(Q(1, 2), 1, 1, 2, 1)]
        run = timing_bounds(Q(3, 2), slab)
        self.assertEqual(run.duration, Q(1, 2))
        self.assertEqual(run.data_gap, 0)
        self.assertEqual(run.data_overlap, Q(1, 2))
        self.assertEqual(run.pump_gap, Q(1, 2))
        self.assertIsNone(run.pump_overlap)
        self.assertIsNone(run.closest_sq)
        self.assertIsNone(run.earliest)
        exact = timing_bounds(Q(3, 2), slab, speed_error=Q(1, 2))
        self.assertEqual(exact.pump_gap, 0)
        self.assertEqual(exact.earliest, Q(1, 2))

    def test_pairwise_projection_misses_corner(self):
        # End intervals reduce to x=0.3, z=-0.4. Both fit each separate axis.
        slabs = [(1, Q(4, 5), Q(1, 5), Q(1, 10), Q(9, 10))]
        small = timing_bounds(1, slabs, radius=Q(2, 5))
        self.assertEqual((small.data_overlap, small.pump_overlap), (1, 1))
        self.assertEqual(small.closest_sq, Q(1, 4))
        self.assertTrue(small.excluded)
        boundary = timing_bounds(1, slabs, radius=Q(2, 5), radius_error=Q(1, 10))
        self.assertFalse(boundary.excluded)
        self.assertEqual(boundary.earliest, 1)

    def test_late_projected_entry(self):
        slabs = [(1, 4, 1, 1, 3)]
        self.assertEqual(timing_bounds(1, slabs, radius=0).earliest, Q(1, 2))
        run = timing_bounds(1, slabs, radius=Q(1, 8))
        self.assertEqual(run.data_overlap, Q(1, 5))
        self.assertEqual(run.pump_overlap, Q(1, 4))
        self.assertEqual(run.earliest, Q(3, 8))

    def test_stationary_slab_and_refinement(self):
        still = timing_bounds(2, [(1, 0, 0, 0, 0)])
        self.assertTrue(still.excluded)
        self.assertEqual((still.data_gap, still.pump_gap), (1, 3))
        slabs = [(1, 0, 0, 0, 0), (1, 2, 2, 3, 3)]
        run = timing_bounds(2, iter(slabs))
        self.assertEqual(run.earliest, Q(3, 2))
        self.assertEqual(run, timing_bounds(2, [(1, 0, 0, 0, 0)]+[(Q(1, 7), 2, 2, 3, 3)]*7))

    def test_rectangle_against_enumerated_lattice(self):
        # Vertices and zero lie on this quarter-unit lattice.
        for caps in product((0, Q(1, 4), Q(3, 4), 1), repeat=4):
            xp, xm, zp, zm = caps
            run = timing_bounds(Q(5, 4), [(1, *caps)])
            distances = [x*x+z*z for x, z in product((Q(j, 4) for j in range(-2, 3)), repeat=2)
                         if Q(1, 2)-xm <= x <= xp-Q(1, 2)
                         and Q(3, 4)-zm <= z <= zp-Q(3, 4)]
            self.assertEqual(run.closest_sq, min(distances, default=None))
            self.assertEqual(run.excluded, not any(s <= Q(9, 64) for s in distances))

    def test_invalid_values(self):
        for d in (0, -1, .5, True, math.nan, math.inf):
            with self.assertRaises(ValueError):
                flat_contact(d)
        for radius, time in ((-1, 1), (0, -1), (0, math.inf), (math.nan, 0)):
            with self.assertRaises(ValueError):
                flat_sphere_reachable(1, radius, time)
        for slabs in ([], [(0, 1, 2, 3, 4)], [(1, 1, 1, -1, 1)], [(1, 1, 2, 3)],
                      [(1, math.inf, 0, 1, 0)], [(1, 1, 1, 0, False)]):
            with self.assertRaises(ValueError):
                timing_bounds(1, slabs)
        for kwargs in (dict(radius_error=-1), dict(radius=-1), dict(speed_error=math.nan)):
            with self.assertRaises(ValueError):
                timing_bounds(1, [(1, 1, 1, 1, 1)], **kwargs)


class ContrastTests(unittest.TestCase):
    def test_walsh_basis_and_reversed_mapping(self):
        words = [f"{k:04b}" for k in range(16)]
        for active in words:
            rows = {w: math.prod((-1 if x=="1" else 1) for x,m in zip(w,active) if m=="1")
                    for w in reversed(words)}
            for mask in words:
                self.assertEqual(walsh_contrast(rows, mask), int(active==mask))
                if mask != "0000":
                    self.assertLessEqual(abs(walsh_contrast(rows, mask)), flip_bound(rows, mask))

    def test_inactive_sign_and_sharp_error(self):
        eps = Q(1, 10**50)
        base = [Q(i//2) for i in range(16)]
        self.assertEqual(walsh_contrast(base), 0)
        self.assertEqual(flip_bound(base), 0)
        shifted = [x + (-1)**i.bit_count()*eps for i,x in enumerate(base)]
        self.assertEqual(walsh_contrast(iter(shifted)), eps)
        self.assertEqual(flip_bound(shifted), eps)

    def test_mixed_term_and_parseval(self):
        rows = [Q(i**5-3*i, 71) for i in range(16)]
        coeffs = [walsh_contrast(rows, f"{i:04b}") for i in range(16)]
        self.assertEqual(sum(c*c for c in coeffs), sum(x*x for x in rows)/16)
        for i in range(1,16):
            self.assertLessEqual(abs(coeffs[i]), flip_bound(rows, f"{i:04b}"))
        self.assertEqual(walsh_contrast([1]*12+[-1]*4, "1100"), -Q(1, 2))

    def test_invalid_tables(self):
        for rows in ([], [0]*15, [0]*17, {str(i): 0 for i in range(16)},
                     [0]*15+[math.inf], [math.nan]*16, [True]*16):
            with self.assertRaises(ValueError):
                walsh_contrast(rows)
        for mask in ("0", "1102", 15, None):
            with self.assertRaises(ValueError):
                walsh_contrast([0]*16,mask)
        with self.assertRaises(ValueError):
            flip_bound([1]*16,"0000")


if __name__ == "__main__":
    unittest.main()
