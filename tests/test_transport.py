"""Transport tests compare elementary, numerical and analytic limits."""
import unittest
import numpy as np
from scipy.integrate import quad

from gravity_computer import transport as tr


class TransportTests(unittest.TestCase):
    def setUp(self):
        self.t=tr.propagate(*tr.CONTROLS[0],512)

    def test_flat(self):
        for f in (tr.rectangles,tr.propagate):
            t=f(0.,0.)
            np.testing.assert_allclose([t.A,t.B,t.C,t.D],[[1,1],[2.25]*2,[0,0],[1,1]])
            np.testing.assert_allclose(t.ratio,1.)
            self.assertEqual(t.gain,1.)
            self.assertEqual(t.caustic,float('inf'))

    def test_control_area(self):
        for u in [0.,1.]:
            area=quad(lambda x:tr.profile(x,2.,-3.),u-.125,u+.125)[0]
            self.assertAlmostEqual(area,2 if u==0 else -3,places=13)
        self.assertEqual(tr.profile(.125,2.,-3.),0)

    def test_square_and_cosine(self):
        for i in range(2):
            square=tr.rectangles(*tr.tune(i,square=True))
            smooth=tr.propagate(*tr.tune(i),steps=256)
            for t in [square,smooth]:
                np.testing.assert_allclose(t.ratio,[4/3,5/6],atol=1e-10,rtol=0)
                np.testing.assert_allclose(t.A*t.D-t.B*t.C,1.,atol=2e-11,rtol=0)
                self.assertGreater(t.caustic,3.)
                self.assertAlmostEqual(t.gain,tr.G0,places=10)
                np.testing.assert_allclose(t.A*t.launch_offset,tr.PROBE*t.B)
            self.assertGreater(np.linalg.norm(square.C-smooth.C),.001)

    def test_profile_symmetry_and_order(self):
        a,b=tr.CONTROLS[0]
        t=tr.propagate(-a,-b,512)
        for col in ('A','B','C','D'):
            np.testing.assert_allclose(getattr(self.t,col),getattr(t,col)[::-1])
        self.assertGreater(np.linalg.norm(tr.propagate(b,a).ratio-self.t.ratio),.01)

    def test_quartic_convergence(self):
        for a,b in tr.CONTROLS:
            errors=[np.max(abs(tr.propagate(a,b,n).A-tr.TARGET)) for n in (16,32,64)]
            self.assertTrue(all(14<e/f<17 for e,f in zip(errors,errors[1:])))

    def test_tidal_from_metric(self):
        # Independent second difference of the prescribed strain, in phase units.
        p=np.linspace(-45,45,111)
        def strain(x):
            return np.cos(x/32.)**4*np.exp(1j*x)
        h=1e-4
        numeric=(2*strain(p)-strain(p-h)-strain(p+h))/h**2
        np.testing.assert_allclose(numeric,tr.tidal(p/(2*np.pi*1024)),atol=2e-7)
        self.assertEqual(tr.tidal(.1),0.)
        self.assertAlmostEqual(tr.tidal(0),1+1/256)

    def test_exact_clock(self):
        t=self.t
        for j in (0,1):
            desired,measured=tr.received(0,t,t,j)
            self.assertAlmostEqual(abs(desired-measured),0.,places=10)
        self.assertLess(max(tr.score(t,t,32)),.04)
        self.assertGreater(max(tr.score(t,t,64)),.04)
        self.assertGreater(min(tr.score(t,tr.propagate(0,0))),.99)

    def test_clock_is_frozen(self):
        a,b=tr.CONTROLS[0]
        changed=tr.propagate(a*1.00001,b*.99999,512)
        self.assertGreater(max(tr.score(self.t,changed)),.08)
        self.assertLess(max(tr.score(changed,changed)),.005)

    def test_invalid_geometry(self):
        for f in (tr.rectangles,tr.propagate):
            for values in ((0.,45.),(-2.,0.),(float('nan'),0.)):
                with self.assertRaises(ValueError):
                    f(*values)
            with self.assertRaises(ValueError):
                f(1.,2.,width=.51)
        for t in (-2.,20.):
            with self.assertRaises(ValueError):
                tr.received(t,self.t,self.t,0)
        with self.assertRaises(ValueError):
            tr.tidal(0,cycles=2)
