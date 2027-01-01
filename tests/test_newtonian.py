"""Exact checks of the Newtonian chart prescription and its margins."""
from fractions import Fraction as Q
from itertools import product
import unittest

from gravity_computer.newtonian import (
    HISTORY_LIMIT, OUTPUT_LIMIT, TOLERANCE, affine_target, center, decode,
    recover_target,
)


class NewtonianTests(unittest.TestCase):
    def test_truth_and_history(self):
        for word in product((0, 1), repeat=2):
            a, b = word
            bit = int(not (a and b))
            output = affine_target(center(a, b))
            sign = 1-2*bit
            self.assertEqual(output, (sign, sign, 2*a+b, 0))
            label = decode(output)
            self.assertEqual(label.inputs, word)
            self.assertEqual(label.children, (bit, bit))
            self.assertEqual(label.output_errors, (0, 0))
            self.assertEqual(label.history_error, 0)
            if any(word):
                with self.assertRaises(ValueError):
                    affine_target(output)

    def test_boundary_round_trips(self):
        offsets = [(Q(3, 50), 0, Q(-2, 25), 0)]
        offsets += [tuple(Q(s, 20) for s in signs)
                    for signs in product((-1, 1), repeat=4)]
        for word in product((0, 1), repeat=2):
            for offset in offsets:
                point = tuple(u+v for u,v in zip(center(*word),offset))
                out = affine_target(point)
                self.assertEqual(decode(out).inputs, word)
                self.assertEqual(recover_target(out), point)

    def test_at_strict_margins(self):
        self.assertEqual(OUTPUT_LIMIT, Q(3, 100))
        self.assertEqual(HISTORY_LIMIT, Q(81, 200))
        for word in product((0, 1), repeat=2):
            for axis, sign in product(range(4), (-1, 1)):
                point = list(center(*word))
                point[axis] += Q(sign, 10)
                out = list(affine_target(point))
                out[axis] += sign*(TOLERANCE - Q(1, 10**60))
                self.assertEqual(decode(out).inputs, word)
                out[axis] += Q(sign, 10**60)
                with self.assertRaises(ValueError):
                    decode(out)

    def test_exclude_wrong_tag_or_sign(self):
        for point in [(-1, -1, 3, 0), (1, -1, 0, 0), (-1, -1, Q(1, 2), 0)]:
            with self.assertRaises(ValueError):
                decode(point)

    def test_domain(self):
        for point in [(0, 0, 0, 0), (1, 1, Q(1, 10), Q(1, 1000)),
                      (1., 1, 0, 0), (1, 1, 0)]:
            with self.assertRaises(ValueError):
                affine_target(point)
        for word in [(0, 2), (False, 1)]:
            with self.assertRaises(ValueError):
                center(*word)

    def test_readout_is_weaker_than_exact_image(self):
        point = (Q(-487, 500), -1, 0, 0)
        self.assertEqual(decode(point).inputs, (0, 0))
        with self.assertRaises(ValueError):
            recover_target(point)

    def test_symplectic_on_coordinate_basis(self):
        def form(a, b):
            return a[0]*b[2] - a[2]*b[0] + a[1]*b[3] - a[3]*b[1]
        basis = [tuple(Q(int(i == j), 10) for j in range(4)) for i in range(4)]
        for word in product((0, 1), repeat=2):
            base = center(*word)
            def image(step):
                point = tuple(u+v for u,v in zip(base,step))
                return tuple(u-v for u,v in zip(affine_target(point),affine_target(base)))
            for a, b in product(basis, repeat=2):
                self.assertEqual(form(a,b), form(image(a),image(b)))
