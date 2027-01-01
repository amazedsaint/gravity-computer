"""Checks for the prescribed one-amplitude pumped gate and its wiring."""

from dataclasses import replace
from fractions import Fraction as Q
from itertools import product
import math
import random
import unittest

from gravity_computer.pumped import rotate, run_tree, undo


class RotationTests(unittest.TestCase):
    def test_signed_nand_and_history(self):
        histories = set()
        for a, b in product((0, 1), repeat=2):
            x, y = 1 - 2*a, 1 - 2*b
            left, right, record = rotate(x, y, 1)
            sign = 2*a*b - 1
            self.assertEqual((left, right), (sign, sign))
            self.assertEqual(undo(left, right, record), (x, y, 1, 1, 0, 0))
            if sign == -1:
                histories.add(record)
        self.assertEqual(len(histories), 3)
        self.assertEqual(rotate(0, -1, 1)[:2], (0, 0))
        self.assertEqual(rotate(1, 1, 0)[:2], (0, 0))

    def test_exact_noise_corners(self):
        for x, y in product((-110, -90, 90, 110), repeat=2):
            x, y = Q(x, 100), Q(y, 100)
            sign = 1 if x < 0 and y < 0 else -1
            for g in (Q(99, 100), Q(101, 100)):
                left, right, record = rotate(x, y, g)
                self.assertEqual(undo(left, right, record), (x, y, g, g, 0, 0))
                self.assertEqual(left**2 + right**2 + record.energy, x**2 + y**2 + 3*g**2)
                for port in (left, right):
                    self.assertLess(abs(port - sign), Q(64, 1000))

    def test_sharp_bound_is_attained(self):
        lower = Q(1891, 1000)**2 / 2 - 1
        upper = Q(2111, 1000)**2 / 2 - 1
        self.assertLess(lower * upper, 1)
        bound = 1 - Q(99, 100) * 2 * lower / (1 + lower**2)
        self.assertEqual(bound, Q(242912166161, 6483400926161))
        left, right, _ = rotate(Q(-9, 10), Q(-9, 10), Q(99, 100))
        self.assertEqual((1 - left, 1 - right), (bound, bound))

    def test_nonfinite_amplitudes(self):
        for value in (math.inf, -math.inf, math.nan, 1j):
            with self.assertRaises(ValueError):
                rotate(1, -1, value)
            with self.assertRaises(ValueError):
                run_tree(value, [(-1, 1)])


class TreeTests(unittest.TestCase):
    def test_clean_fork_energy(self):
        for a, b, c, d in product((-1, 1), repeat=4):
            supplies = ((b, 1), (c, 1), (d, 1))
            tree = run_tree(a, supplies)
            self.assertEqual(tree.recover(), (a, supplies))
            bill = tree.audit()
            self.assertEqual((bill.data, bill.auxiliary, bill.history, bill.outputs), (4, 9, 9, 4))
            self.assertEqual(bill.residual, 0)
            root = 1 if a == b == -1 else -1
            expected = tuple(1 if root == y == -1 else -1 for y in (c, c, d, d))
            self.assertEqual(tree.leaves, expected)

    def test_partial_tree_uses_actual_ports_and_preserves_the_spare(self):
        x = Q(-9, 10)
        supplies = ((x, Q(99, 100)), (-1, 1))
        tree = run_tree(x, iter(supplies))
        left, right, _ = rotate(x, *supplies[0])
        self.assertNotEqual(left, 1)
        self.assertEqual(tree.records[1].x, left)
        self.assertEqual(tree.leaves, (right, *rotate(left, -1, 1)[:2]))
        self.assertNotEqual(tree.leaves[1], rotate(1, -1, 1)[0])
        self.assertEqual(tree.audit((x, supplies)).residual, 0)

    def test_noisy_levels(self):
        rng = random.Random(73)
        supplies = tuple(
            (rng.choice((-1, 1)) * rng.uniform(.9, 1.1), rng.uniform(.99, 1.01))
            for _ in range(2**10 - 1)
        )
        tree = run_tree(-.9, supplies)
        targets = [1]  # external input is bit one
        for i, (y, _) in enumerate(supplies):
            bit = 1 - targets[i] * int(y < 0)
            targets.extend((bit, bit))
        for port, bit in zip(tree.leaves, targets[len(supplies):], strict=True):
            self.assertLess(abs(port - (1 - 2*bit)), .064)
        self.assertAlmostEqual(tree.audit((-.9, supplies)).residual, 0)

    def test_corruption_and_missing_ports(self):
        with self.assertRaises(ValueError):
            run_tree(1, [])
        tree = run_tree(1, [(1, 1)])
        rec, = tree.records
        for bad in (
            replace(tree, leaves=(1, -1)),  # energy alone cannot detect this
            replace(tree, leaves=(-1,)),
            replace(tree, leaves=(math.nan, -1)),
            replace(tree, records=(rec._replace(rest=Q(1, 10**30)),)),
        ):
            with self.assertRaises(ValueError):
                bad.audit()

    def test_valid_alternative_history_needs_trusted_inputs(self):
        tree = run_tree(1, [(-1, 1)])
        other = run_tree(-1, [(1, 1)])
        self.assertEqual(tree.leaves, other.leaves)
        self.assertEqual(tree.audit(), other.audit())
        with self.assertRaises(ValueError):
            tree.audit(other.recover())


if __name__ == "__main__":
    unittest.main()
