import unittest

import numpy as np

from gravity_computer.radiation import (ETA, PARENT, K, basis, carriers, frame, gap,
                                        probes, readout, residual, square)


class Radiation(unittest.TestCase):
    def test_frames_and_isolation(self):
        for side in (-1, 1):
            m = frame(side)
            np.testing.assert_allclose(m.T @ ETA @ m, ETA, atol=1e-14)
            np.testing.assert_allclose(m @ PARENT[2], -K, atol=1e-14)
            legs = carriers(side)
            np.testing.assert_allclose(legs.sum(0), m @ K, atol=1e-14)
            np.testing.assert_allclose(square(legs), 0, atol=1e-14)
            self.assertGreater(gap(side), .08)
            self.assertLess(gap(side, 0), 1e-13)
        self.assertGreater(np.linalg.norm((frame(1)-frame(-1)) @ K), 1)

    def test_both_children(self):
        for side in (-1, 1):
            legs = carriers(side)
            wave = probes(legs, side)
            p = residual(legs[:4], wave[:4])
            np.testing.assert_allclose(p[1:3, 1:3], np.diag([-14, 14]), atol=1e-12)
            with self.assertRaises(ValueError):
                residual(legs, wave)
            difference = residual(legs, wave, parent_inverse=1)-residual(
                legs, wave, parent_inverse=0)
            projection = readout(difference, legs.sum(0), side)
            np.testing.assert_allclose(projection, [-196*side, 0], atol=1e-8, rtol=0)
            # Erase any one fresh pump. No mixed channel should remain.
            wave[-1] = 0.
            self.assertFalse(residual(legs, wave, parent_inverse=1).any())

    def test_gauge_and_cross(self):
        legs = carriers(1)
        waves = probes(legs, 1)
        pk = legs[:4].sum(0)
        joined = np.vstack([pk, legs[4:]])
        v = np.array([.2, .3, -.4, .7])
        pure = np.outer(pk, v)+np.outer(v, pk)
        slope = residual(joined, np.concatenate([pure[None], waves[4:]]))
        np.testing.assert_allclose(readout(slope, joined.sum(0), 1), 0, atol=1e-12)
        waves[2] = basis(legs[2], [1, 0, 0])[0]
        self.assertAlmostEqual(residual(legs[:4], waves[:4])[1, 2], -13)

    def test_degenerate(self):
        with self.assertRaises(ValueError):
            frame(0)
        with self.assertRaises(ValueError):
            basis(K, [0, 0, 1])
