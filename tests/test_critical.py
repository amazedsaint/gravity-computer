"""Threshold and resolution checks using labeled toy scans and archived statistics."""

import json
import unittest
from copy import deepcopy
from fractions import Fraction
from math import inf, nan
from pathlib import Path

from gravity_computer.critical import ROWS, bracket, common_window, compare_runs


class ThresholdTests(unittest.TestCase):
    def test_midpoint_and_unresolved(self):
        known = {1: "dispersed", 2: "dispersed", 4: "trapped"}
        self.assertEqual(bracket(known).midpoint, 3)
        scan = bracket({**known, 3: "unresolved"})
        self.assertEqual((scan.dispersed, scan.trapped), (2, 4))
        self.assertEqual(scan.unresolved, (3,))
        self.assertIsNone(scan.midpoint)
        self.assertEqual(scan.span, (1, 2))
        self.assertIsNone(bracket({**known, 1.5: "unresolved"}).span)

    def test_no_collapse_inference(self):
        for samples in [{}, {1: "dispersed", 2: "unresolved"}, {3: "trapped"}]:
            scan = bracket(samples)
            self.assertIsNone(scan.midpoint)
            self.assertIsNone(common_window([dict.fromkeys(ROWS, scan)]))
        for samples in [{2: "trapped", 3: "dispersed"}, {1: "solver failed"},
                        {nan: "trapped"}, {-1: "dispersed"}]:
            with self.assertRaises(ValueError):
                bracket(samples)

    def test_common_setting_covers_every_row_and_group(self):
        br = bracket({1: "dispersed", 9: "dispersed", 10: "trapped"})
        scans = dict.fromkeys(ROWS, br)
        tests = dict.fromkeys(ROWS, (2, 12))
        tests["10"] = (4, 11)
        self.assertEqual(common_window([scans, tests], uncertainty=0.5, jitter=0.25),
                         (6, 6.8))
        self.assertIsNone(common_window([scans, tests], uncertainty=1, jitter=0.5))
        tests["00"] = (9, 12)
        self.assertIsNone(common_window([scans, tests], jitter=0))  # Upper end excluded.

    def test_exact_one_percent_boundary(self):
        jitter = Fraction(1, 100)
        self.assertIsNone(common_window([dict.fromkeys(ROWS, (99, 101))], jitter=jitter))
        window = common_window([dict.fromkeys(ROWS, (99, 102))], jitter=jitter)
        self.assertEqual(window, (100, Fraction(10200, 101)))

    def test_incomplete_or_invalid_intervals(self):
        for groups in [[], [{"00": (1, 2)}], [dict.fromkeys(ROWS, (0, inf))],
                       [dict.fromkeys(ROWS, (1, 1))], [dict.fromkeys(ROWS, (-1, 1))]]:
            with self.assertRaises(ValueError):
                common_window(groups)
        for uncertainty, jitter in [(-1, 0), (inf, 0), (0, nan), (0, 1)]:
            with self.assertRaises(ValueError):
                common_window([dict.fromkeys(ROWS, (0, 1))], uncertainty, jitter)


class ResolutionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        archive = Path(__file__).resolve().parents[1] / "results" / "pump.json"
        runs = json.loads(archive.read_text())
        cls.pumped = [runs[f"plus{n}"] for n in (16, 8, 12)]
        cls.off = [runs[f"base{n}"] for n in (8, 12, 16)]

    def test_matched_signed_changes(self):
        for r in compare_runs(self.pumped, self.off):
            self.assertEqual(r.resolutions, (8, 12, 16))
            self.assertAlmostEqual(r.delta[-1], -4.107e-10, delta=1e-13)
            self.assertAlmostEqual(r.spread, 2.432e-8, delta=1e-11)
            self.assertFalse(r.above_spread)
        for r in compare_runs(self.pumped, self.off, width=0.5):
            self.assertGreater(min(r.delta), 0)
            self.assertFalse(r.above_spread)

    def test_synthetic_clean_gain_on_one_port(self):
        runs = deepcopy(self.pumped)
        for run in runs:
            child = run["ports"][0][0]["child"]
            child["projection"] = [-0.01] * 3 + [0.01]
            child["relative"] = [0] * 4
        left, right = compare_runs(runs, self.off)
        self.assertTrue(left.above_spread)
        self.assertFalse(right.above_spread)
        self.assertFalse(compare_runs(runs[1:], self.off[:2])[0].above_spread)

    def test_mismatches_rejected(self):
        for name, value in [("pump", -1), ("eps", 0.005), ("late", True),
                            ("cfl", 0.5), ("erase", True), ("n", 8), ("n", 22)]:
            runs = deepcopy(self.pumped)
            runs[0]["config"][name] = value
            with self.assertRaises(ValueError):
                compare_runs(runs, self.off)
        with self.assertRaises(ValueError):
            compare_runs(self.pumped, self.off, width=0.75)
        with self.assertRaises(ValueError):
            compare_runs(self.pumped, self.off[:-1])
        with self.assertRaises(ValueError):
            compare_runs(self.pumped, self.pumped)


class BackgroundTests(unittest.TestCase):
    def test_explicit_vectors_with_nonunit_child(self):
        from gravity_computer.critical import background_bounds
        # Signed target vector (2,0), epsilon=1. Input rows share a large offset.
        # A perpendicular contaminant on 01 yields a strict gap between bounds.
        rows = [(5,3),(5,5),(5,3),(9,3)]
        basis = [(0,2),(0,0),(1,-.5)]
        data = dict(gram=[[x*a+y*b for a,b in basis] for x,y in basis],
                    norms=[(x*x+y*y)**.5 for x,y in rows],
                    child=dict(projection=[x/2 for x,y in rows],
                               relative=[(49+y*y)**.5/2 for x,y in rows]))
        result = background_bounds(data,1)
        self.assertEqual(result.lower,0)
        self.assertAlmostEqual(result.upper,1)
        data['norms'][0] *= 2
        with self.assertRaises(ValueError):
            background_bounds(data,1)

    def test_midpoint_attainment_both_ports(self):
        from gravity_computer.critical import background_bounds
        runs = json.loads((Path(__file__).resolve().parents[1]/'results/critical.json').read_text())
        for n in (8,12,16):
            for port in runs['ten'+str(n)]['ports']:
                for row in port:
                    bounds = background_bounds(row,.01)
                    self.assertGreater(bounds.lower,1.)
                    self.assertAlmostEqual(bounds.lower,bounds.upper,places=12)
