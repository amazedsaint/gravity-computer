from contextlib import redirect_stdout
import io
import json
import math
import unittest
import numpy as np
from gravity_computer import wave_tree, separation, optimal_mismatch, shutter
from gravity_computer.cli import main
from gravity_computer.diffraction import propagate


class DiffractionTest(unittest.TestCase):
    def test_feedback(self):
        self.assertAlmostEqual(separation(1/112, 1).per_channel, 7/17)
        self.assertAlmostEqual(separation(1/112, 2).joint_binary, 28/51)
        self.assertIsNone(separation(math.nextafter(1/112, 1)).per_channel)

    def test_branching(self):
        for i in range(1, 10):
            a = separation(1/112, i)
            b = separation(1/112, i+1)
            self.assertAlmostEqual((b.joint_binary/a.joint_binary)**2, 8/9)
            self.assertAlmostEqual(10**a.log10_per_channel, a.per_channel)

    def test_physical_scale(self):
        a = wave_tree(4.77e18, 900, .001)
        self.assertAlmostEqual(a.per_channel/1e-55, 2.437800798)
        self.assertEqual(a, wave_tree(9.54e18, 450, .001))
        self.assertIsNone(wave_tree(4.56e45, 900, .001).joint_binary)
        self.assertEqual(wave_tree(0, 900, .001).per_channel, 0)

    def test_dark(self):
        b, neg, _, drift, balance = propagate(nodes=8, steps=32, seed=0.)
        for i in (3, 5, 8, 10, 13, 15):
            self.assertEqual(b[i]+neg[i], 0.)
        self.assertLess(max(drift, balance), 1e-12)

    def test_two_signs(self):
        b, neg, _, drift, balance = propagate(nodes=8, steps=64)
        self.assertTrue(np.all(b >= neg))
        self.assertGreater(neg[3], 0)
        self.assertGreater(b[15], 0)
        self.assertLess(max(drift, balance), 1e-12)

    def test_bad_arguments(self):
        for bad in (0, -1, True, 1.5):
            self.assertRaises(ValueError, separation, .005, bad)
            self.assertRaises(ValueError, optimal_mismatch, bad)
        for x in (-1, math.inf, math.nan, True):
            self.assertRaises(ValueError, separation, x)
            self.assertRaises(ValueError, shutter, ripple=x)
            self.assertRaises(ValueError, wave_tree, 1, 900, x)
        self.assertRaises(ValueError, propagate, steps=0)
        self.assertRaises(ValueError, optimal_mismatch, 3)
        self.assertRaises(ValueError, shutter, width_us=0)

    def test_shutters(self):
        self.assertEqual(shutter(0), 0)
        self.assertEqual(shutter(3000), 20000)
        self.assertAlmostEqual(shutter(-.8, extra_tv=.00008), 9.79582241)
        self.assertAlmostEqual(optimal_mismatch(2500), 8.08108293)
        self.assertAlmostEqual(optimal_mismatch(2), shutter(1000))
        self.assertLess(optimal_mismatch(4), shutter(500))

    def test_cli(self):
        with redirect_stdout(io.StringIO()) as out:
            main(['tree', '--depth', '1000', '--json'])
        self.assertLess(json.loads(out.getvalue())['result']['log10_per_channel'], -26000)
        with redirect_stdout(io.StringIO()) as out:
            main(['shutter', '--json'])
        self.assertEqual(json.loads(out.getvalue())['result']['mismatch_ppm'], shutter())
