import unittest

import numpy as np
from gravity_computer.energy import C


class Resonator(unittest.TestCase):
    def test_quadrature(self):
        from gravity_computer.resonator import rails
        x = np.linspace(-5,5,1001)
        a,b = rails(x)
        np.testing.assert_allclose(a+b,1.)
        np.testing.assert_allclose(a-b,2*x/(1+x*x),atol=1.e-14)

    def test_both_children(self):
        from gravity_computer.resonator import gate, children
        for a in (-1,1):
            for b in (-1,1):
                parent = gate(a,b)
                self.assertAlmostEqual(parent, -1 if a==b==1 else 1)
                np.testing.assert_allclose(children(a,b,-1,1), (parent,1,-parent), atol=1.e-6)

    def test_power_and_noise(self):
        from gravity_computer.resonator import budget
        length, force, power, ratio, rms = budget()
        self.assertAlmostEqual(power/C/force,1/np.sqrt(3))
        self.assertTrue(length < 4.e-11 and ratio > 1300 and rms > 1)
        with self.assertRaises(ValueError):
            budget(halfwidth=0)


class Parity(unittest.TestCase):
    def test_factor_and_current(self):
        from gravity_computer.parity import ratio, scatter
        r,t = scatter(2,.4)
        np.testing.assert_allclose(r[1],ratio(2,.4)*r[0],atol=1.e-8)
        np.testing.assert_allclose(t[0],t[1],atol=1.e-8)
        np.testing.assert_allclose(abs(t)**2+abs(r)**2,1.,atol=1.e-8)
        self.assertTrue(.310 < abs(r[0])**2 < .311)

    def test_packet(self):
        from gravity_computer.parity import packet_bound, pole, ratio, scatter
        self.assertEqual(ratio(2,2),1j)
        self.assertEqual(pole(3),10)
        self.assertAlmostEqual(packet_bound(1.),1/2601)
        self.assertLess(packet_bound(.95),.0015)
        # Mix unequal partial waves with energy weights, including absorption.
        weight = np.array([.01,.1,.89])
        terms = [(2,.2),(2,.4),(2,1.)]
        escaped = weight*np.array([abs(scatter(l,w)[0,0])**2 for l,w in terms])
        q = escaped@np.array([ratio(l,w).imag for l,w in terms])/escaped.sum()
        self.assertLess(escaped.sum(),packet_bound(q))
        with self.assertRaises(ValueError):
            packet_bound(1.01)
        with self.assertRaises(ValueError):
            pole(1)
