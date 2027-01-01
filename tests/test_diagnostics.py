"""Independent checks of the signed, fixed-template two-port diagnostic."""

import unittest
from math import inf, nan

from examples.screen import archived_screens
from gravity_computer.diagnostics import screen_summaries, screen_waveforms


class DiagnosticTests(unittest.TestCase):
    def test_exact_nonunit_template(self):
        rows = [(-0.75, -1.0)] * 3 + [(0.75, 1.0)]
        result = screen_waveforms((rows, rows), (3, 4), 0.25)
        self.assertTrue(result.passes_waveform and result.passes_direction)
        self.assertEqual(result.worst_error, 0)
        self.assertEqual(result.ports[1].mixed, 0.5)

    def test_exact_copy_at_zero_tolerance(self):
        rows = [(-0.01, -0.01)] * 3 + [(0.01, 0.01)]
        result = screen_waveforms((rows, rows), (1, 1), 0.01, tolerance=0)
        self.assertTrue(result.passes_waveform and result.passes_direction)

    def test_orthogonal_history_fails_on_one_port(self):
        clean = [(-1, 0)] * 3 + [(1, 0)]
        dirty = [(-1, 0.08)] + clean[1:]
        result = screen_waveforms((clean, dirty), (1, 0), 1)
        self.assertTrue(result.passes_direction)
        self.assertFalse(result.passes_waveform)
        self.assertEqual(result.ports[1].errors, (0.08, 0, 0, 0))
        self.assertEqual(result.worst_error, 0.08)

    def test_common_offset_cancels_but_is_not_removed(self):
        rows = [(99,)] * 3 + [(101,)]
        result = screen_waveforms((rows, rows), (1,), 1)
        self.assertTrue(result.passes_direction)
        self.assertEqual(result.worst_error, 100)
        self.assertFalse(result.passes_waveform)

    def test_sharp_bound_and_sign(self):
        # Residuals alternate in the mixed direction. The lower bound is attained.
        port = ([-1.125, -0.875, -0.875, 0.875], [0.125] * 4)
        result = screen_summaries((port, port), 1, tolerance=0.125)
        self.assertEqual(result.ports[0].mixed, 0.375)
        self.assertTrue(result.passes_direction and result.passes_waveform)
        self.assertFalse(screen_summaries((port, port), 1, 0.124).passes_direction)
        flipped = ([1, 1, 1, -1], [2] * 4)
        self.assertFalse(screen_summaries((port, flipped), 1, 0.125).passes_direction)

    def test_malformed_inputs(self):
        rows = [(0,)] * 4
        for ports, t, eps in [
            ([rows], [1], 1), ([rows, rows[:3]], [1], 1), ([rows] * 2, [1, 0], 1),
            ([rows] * 2, [0], 1), ([rows] * 2, [inf], 1), ([rows] * 2, [1], 0),
            ([rows] * 2, [1], nan), ([rows, [(nan,)] * 4], [1], 1),
        ]:
            with self.assertRaises(ValueError):
                screen_waveforms(ports, t, eps)
        for proj, error, tol in [(nan, 1, 0.1), (0, -1, 0.1), (0, 0, 0.1),
                                 (0, inf, 0.1), (0, 1, nan), (0, 1, -0.1)]:
            with self.assertRaises(ValueError):
                screen_summaries([([proj] * 4, [error] * 4)] * 2, 1, tol)

    def test_pump_archive(self):
        rows = list(archived_screens())
        self.assertEqual(len(rows), 36)
        self.assertTrue(all(not s.passes_waveform and not s.passes_direction for _, _, s in rows))
        q = [p.mixed for _, _, s in rows for p in s.ports]
        self.assertAlmostEqual(min(q), -4.23398635e-8, delta=1e-15)
        self.assertAlmostEqual(max(q), 1.78252353e-8, delta=1e-15)
