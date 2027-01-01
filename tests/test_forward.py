import unittest
from math import pi
import numpy as np

from gravity_computer.energy import C, G
from gravity_computer.forward import (WAVELENGTH, bands, control_energy, fourier_mesh,
                                      phase_error, ports, propagate)
from gravity_computer.radiation import basis, residual, square


class Forward(unittest.TestCase):
    def test_coaxial_limit(self):
        # Independent finite-angle evaluation on the exact radiation shell.
        for sigma in (-1, 1):
            for delta in [1e-3, 1e-4, 1e-5]:
                k = np.array([[6*delta, 0., 1.], [-6*delta, 0., 1.],
                              [-6*delta, sigma*12*delta, -1.]])
                k = np.column_stack([np.linalg.norm(k, axis=1), k])
                k[1] *= -1
                out = k.sum(0)
                self.assertAlmostEqual(square(out), 0.)
                h = np.stack([basis(v, [1, 0, 0])[0] for v in k])
                test = basis(out, [1, 0, 0])[0]
                value = square(k[:2].sum(0))*(test*residual(k, h)).sum()/2
                self.assertLess(abs(value-8), 5000*delta**2)

    def test_phases(self):
        for a in (0, 1):
            for b in (0, 1):
                np.testing.assert_allclose(ports(a, b), np.eye(3)[a+b], atol=1e-14)
        n = np.linspace(0, 2.1, 2001)
        power = ports(n, 0)
        angle = (n[:, None]-np.arange(3))*2*pi/3
        np.testing.assert_allclose(power, ((1+2*np.cos(angle))/3)**2, atol=1e-14)
        np.testing.assert_allclose(power.sum(1), 1, atol=1e-14)
        self.assertAlmostEqual(ports(1, 1, step=0.)[0], 1.)

    def test_error(self):
        self.assertLess(sum(phase_error()), .0045)
        lo, hi, top = bands(.006)
        self.assertTrue(lo < .033 and hi > .953 and top < 1.018)
        self.assertGreater(sum(phase_error(width=.00005)), .006)
        self.assertGreater(sum(phase_error(width=.005)), .006)
        phase = 8*G*control_energy()/C**4 * (2*pi/WAVELENGTH)*np.log(4.)
        self.assertAlmostEqual(phase, 4*pi/3)
        with self.assertRaises(ValueError):
            control_energy(radius_ratio=1.)
        with self.assertRaises(ValueError):
            phase_error(width=.9)

    def test_constant_gauge(self):
        seed, q2, r = fourier_mesh(64, .002, .0005, 1.)
        shifted = propagate(seed, q2, np.log(r)+.7, .0002, 6e6, 4)
        direct = propagate(seed, q2, np.log(r), .0002, 6e6, 4)
        np.testing.assert_allclose(shifted, direct*np.exp(.7j), atol=1e-14)
        self.assertAlmostEqual(np.linalg.norm(direct), 1.)
