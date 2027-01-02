from math import pi
import unittest

import numpy as np

from gravity_computer.emission import (C, G, SCALE, SPAN, WAVELENGTH, amplitudes,
                                       direct, energy, fold, fork, reuse)


class FiniteSource(unittest.TestCase):
    def test_direct(self):
        self.assertEqual(direct(1, t=-11.), (0., 0.))
        for b in (1., 2., 4.):
            ray, free = direct(b)
            self.assertGreater(ray, 5.)
            self.assertLess(abs(free), .013)
        for f in (direct, fold):
            with self.assertRaises(ValueError):
                f(1, t=101.)
        with self.assertRaises(ValueError):
            fold(1, t=-11.)
        with self.assertRaises(ValueError):
            fold(1, along=1.)

    def test_symmetry_and_budget(self):
        for b in (1., 2., 4.):
            self.assertEqual(fold(b, across=.03), fold(b, across=-.03))
            self.assertAlmostEqual(fold(b,t=14.2,s=.2), fold(b))
        self.assertAlmostEqual(2*pi/WAVELENGTH*4*G*energy()/C**4*SPAN, 4*pi/3)
        self.assertAlmostEqual(SCALE*SPAN, 4*pi/3)
        self.assertTrue(1.29e36 < energy() < 1.30e36)

    def test_port_fields(self):
        for a in (0, 1):
            for b in (0, 1):
                x = amplitudes(a+b)
                np.testing.assert_allclose(x, np.eye(3)[a+b], atol=1.e-9)
                self.assertAlmostEqual(abs(reuse(x)[0])**2, .5*(1-a*b))
                self.assertAlmostEqual(np.linalg.norm(reuse(x)), 1.)
        self.assertGreater(sum(abs(amplitudes(2,t=20.)[:2])**2), .3)

    def test_margins(self):
        for count, stop, port in ((0.,.1,2),(.95,1.1,2),(1.9,2.1,0)):
            for n in np.linspace(count,stop,21):
                for t in (13.999,14.001):
                    x = amplitudes(n,t=t)
                    self.assertLess(abs(x[2])**2 if port else sum(abs(x[:2])**2), .03)
                    self.assertAlmostEqual(np.linalg.norm(reuse(x)), 1.)

    def test_two_power_outputs(self):
        for n in np.linspace(0.,2.1,501):
            x = amplitudes(n)
            u,v,w = fork(x)
            self.assertAlmostEqual(abs(u)**2,abs(v)**2,places=9)
            self.assertAlmostEqual(2*abs(u)**2,1-abs(w)**2,places=9)
        zero, one = [fork(amplitudes(n)) for n in (0,1)]
        self.assertAlmostEqual(zero[0]/zero[1],1.)
        self.assertAlmostEqual(one[0]/one[1],-1.)
        self.assertAlmostEqual(abs(np.vdot(zero,one)),0.)
        self.assertLess(abs(reuse(amplitudes(.1))[0])**2,.45)
