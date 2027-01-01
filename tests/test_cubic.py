import unittest
import numpy as np

from gravity_computer.cubic import (PORTS, SEEDS, VERTEX, carriers, circular,
                                    geometry, limit, link_gain, rotation, screens)
from gravity_computer.radiation import residual, square
from gravity_computer.energy import energy_unit


class Cubic(unittest.TestCase):
    def test_conjugation(self):
        for side in (-1, 1):
            k = carriers(side)
            u = rotation(side)
            np.testing.assert_allclose(u.T @ u, np.eye(4), atol=1e-15)
            np.testing.assert_allclose(u @ PORTS[2], PORTS[3], atol=1e-15)
            np.testing.assert_allclose(k.sum(0), u @ PORTS[3], atol=1e-15)
            np.testing.assert_allclose(square(k), 0, atol=1e-15)
            waves = screens(k, side)
            inner = residual(k[:3], waves[:3])
            axis = circular(-PORTS[3], SEEDS[3]).conj()
            self.assertAlmostEqual((inner*axis.conj()).sum()/2, 2*VERTEX.conjugate())
            test = circular(k.sum(0), u[1:, 1:] @ SEEDS[3])
            for phase in (0., .7, -2.2):
                h = waves.copy()
                h[2] *= np.exp(1j*phase)
                def value(inv):
                    return residual(k, h, parent_mask=7, parent_inverse=inv)
                full = (value(1)-value(-1))/2
                pole = residual(np.vstack((k[:3].sum(0), k[3:])),
                                np.stack([residual(k[:3], h[:3]), *h[3:]]))
                np.testing.assert_allclose(full, pole, atol=1e-9, rtol=0)
                self.assertAlmostEqual((full*test).sum(), 0)
                self.assertAlmostEqual((full*test.conj()).sum()/2,
                                       -4*abs(VERTEX)**2*np.exp(1j*phase))

    def test_limits_and_budget(self):
        for side in (-1, 1):
            q, _ = geometry(side)
            self.assertAlmostEqual(np.linalg.det(q @ q.T), 981471744/390625)
            self.assertGreater(abs(limit(side)), 200)
            self.assertLess(abs(limit(side, 1., 10.)), 2e-7)
            self.assertLess(abs(limit(side, 100., 10.)), 60)
        self.assertAlmostEqual(link_gain(.001, energy_unit()), 2.75e-5)
        with self.assertRaises(ValueError):
            link_gain(.002, 1)
        with self.assertRaises(ValueError):
            rotation(0)
        with self.assertRaises(ValueError):
            limit(1, 0.)
