import unittest

import numpy as np

from gravity_computer.reversal import clock, route, slab, train, transverse


class Reversal(unittest.TestCase):
    def test_order_and_certificate(self):
        ref = route()
        self.assertLess(ref.exit_v, ref.entry_v)
        self.assertLess(ref.entry_v, 0)
        self.assertLess(ref.receiver_x, 0)
        self.assertAlmostEqual(ref.frequency, 1)
        self.assertAlmostEqual(ref.launch_x, -7.327914568623, places=10)
        self.assertAlmostEqual(ref.gain**2, 3.568009239903, places=10)
        self.assertGreater(ref.next_focus, .83)
        for strength in (.16, -.16):
            a, b, c, d = slab(strength)
            np.testing.assert_allclose(a*d-b*c, 1, atol=1e-11, rtol=0)

    def test_fixed_clock(self):
        t = np.linspace(-.01, .01, 101)
        z, g, x = clock(t)
        zm, gm, xm = clock(t, sign=-1)
        np.testing.assert_allclose([z, g, x], [zm, gm, -xm])
        self.assertAlmostEqual(z[50], 0)
        self.assertAlmostEqual((z[51]-z[49])/(t[51]-t[49]), 1)
        self.assertAlmostEqual(g[50], route().gain)
        self.assertAlmostEqual(x[50], route().launch_x)
        self.assertGreater(abs(clock(0., second=.16001)[0]), 1e-7)

    def test_identical_gate(self):
        for sign in (1, -1):
            link = train(sign)
            self.assertAlmostEqual(link.axis_x**2+link.axis_z**2, 1)
            self.assertAlmostEqual(link.momentum, .75*(1+link.axis_z))
            self.assertAlmostEqual(link.momentum, 1+link.axis_x)
            self.assertAlmostEqual(link.momentum*(2+link.incident**2)/4, .75)
            self.assertAlmostEqual(link.momentum*(2+link.outgoing**2)/4, 1)
            self.assertGreater(link.period, 1.05)
            self.assertAlmostEqual(link.gate_x+(link.period-1.05)*link.incident,
                                   link.launch_x)

    def test_transverse_stability(self):
        _, single = transverse(False)
        self.assertGreater(single.trace(), 2)
        _, pair = transverse(True)
        self.assertAlmostEqual(np.linalg.det(pair), 1)
        self.assertAlmostEqual(pair.trace(), .261333269061)
        self.assertGreater(pair[0, 0], 1)
        self.assertLess((pair@pair)[0, 0], -.64)

    def test_exclusions(self):
        for opts in (dict(second=.04), dict(second=.40), dict(coast=.9),
                     dict(first=np.nan), dict(first=0), dict(samples=4)):
            with self.assertRaises(ValueError):
                route(**opts)
        for t in (-.08, np.nan):
            with self.assertRaises(ValueError):
                clock(t)
