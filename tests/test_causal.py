"""Analytic tests of the projected travel budget. No metric data are used."""

from fractions import Fraction as Q
import math
import unittest

from gravity_computer.causal import causal_bounds


class CausalTests(unittest.TestCase):
    def test_flat_speeds_and_distinct_entry_points(self):
        early = causal_bounds([(Q(1, 4), 1, 1)])
        self.assertEqual(early.left_entry, Q(1, 8))
        self.assertEqual(early.right_entry, Q(1, 8))
        self.assertIsNone(early.overlap)
        self.assertIsNone(early.local_overlap)
        self.assertEqual(early.remaining_gap, Q(1, 2))
        boundary = causal_bounds([(Q(1, 2), 1, 1)])
        self.assertEqual(boundary.remaining_gap, 0)
        self.assertEqual(boundary.overlap, Q(1, 2))
        self.assertEqual(boundary.local_overlap, Q(1, 2))

    def test_unequal_caps_outside_target(self):
        # The projected fronts first touch at x=0.4, outside radius 3/8.
        run = causal_bounds([(1, 9, 1)])
        self.assertEqual(run.overlap, Q(1, 10))
        self.assertEqual(run.left_entry, Q(1, 72))
        self.assertEqual(run.right_entry, Q(1, 8))
        self.assertEqual(run.local_overlap, Q(1, 8))

    def test_slab_interpolation_including_idle_segment(self):
        slabs = [(Q(1, 8), 1, 0), (Q(1, 4), 0, 0), (Q(1, 2), 1, 2)]
        run = causal_bounds(iter(slabs))
        self.assertEqual(run.duration, Q(7, 8))
        self.assertEqual(run.left_entry, Q(1, 8))
        self.assertEqual(run.right_entry, Q(3, 8) + Q(1, 16))
        self.assertEqual(run.overlap, Q(3, 8) + Q(7, 24))
        self.assertEqual((run.rightward, run.leftward), (Q(5, 8), 1))
        self.assertEqual(run.remaining_gap, Q(-5, 8))

    def test_additive_error_counts_twice_for_overlap(self):
        slabs = [(Q(1, 4), 1, 2), (Q(1, 4), 0, 0)]
        run = causal_bounds(slabs, speed_error=Q(1, 4))
        self.assertEqual(run.rightward, Q(3, 8))
        self.assertEqual(run.leftward, Q(5, 8))
        self.assertEqual(run.overlap, Q(1, 2))
        self.assertEqual(run.left_entry, Q(1, 10))
        self.assertEqual(run.right_entry, Q(1, 18))
        self.assertIsNone(causal_bounds(slabs).overlap)

    def test_zero_rates_and_finite_horizon(self):
        still = causal_bounds([(2, 0, 0)], radius=.5)
        self.assertEqual(still.left_entry, 0)
        self.assertEqual(still.right_entry, 0)
        self.assertIsNone(still.local_overlap)
        one = causal_bounds([(1, 0, 2)])
        self.assertIsNone(one.left_entry)
        self.assertEqual(one.right_entry, Q(1, 16))
        self.assertEqual(one.overlap, Q(1, 2))
        self.assertIsNone(one.local_overlap)

    def test_center_and_refinement(self):
        coarse = causal_bounds([(1, 1, 3)], radius=0)
        fine = causal_bounds([(Q(1, 7), 1, 3)] * 7, radius=0)
        self.assertEqual(coarse, fine)
        self.assertEqual(fine.left_entry, Q(1, 2))
        self.assertEqual(fine.right_entry, Q(1, 6))
        self.assertEqual(fine.local_overlap, Q(1, 2))

    def test_exact_values_resolve_strict_separation(self):
        dt = Q(1, 2) - Q(1, 10**25)
        bound = causal_bounds([(dt, 1, 1)])
        self.assertIsNone(bound.overlap)
        self.assertEqual(bound.remaining_gap, Q(2, 10**25))

    def test_invalid_inputs(self):
        for slabs in ([], [(0, 1, 1)], [(-1, 1, 1)], [(1, 2, 3), (0, 1, 1)],
                      [(1, 2)], [(1, 1, -1)], [(1, math.nan, 1)], [(math.inf, 0, 0)]):
            with self.assertRaises(ValueError):
                causal_bounds(slabs)
        for kwargs in (dict(radius=.501), dict(radius=-1), dict(speed_error=-.01),
                       dict(speed_error=True), dict(speed_error=math.inf)):
            with self.assertRaises(ValueError):
                causal_bounds([(1, 1, 1)], **kwargs)


if __name__ == "__main__":
    unittest.main()
