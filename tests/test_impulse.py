import unittest
from math import pi
import numpy as np
from scipy.integrate import solve_ivp

from gravity_computer.impulse import (DURATION, SELF, SPEED, UNIT, incident,
                                       push, stage, tidal, tree)


class Impulse(unittest.TestCase):
    def test_energy(self):
        for n in (0.,.1,.95,1.1,1.9,2.,2.1):
            t,v,total,ports = incident(n)
            self.assertLess(total, 1+1.e-7)
            self.assertLessEqual(np.sum(abs(v)), total+1.e-12)
            self.assertAlmostEqual(v.sum(),total-2*ports[2])
            self.assertLess(abs(v.sum()-(1 if n<1.5 else -1)),.087)
        self.assertGreater(incident(2.,offset=6.)[1].sum(),0.)
        self.assertTrue(2.65e-6 < UNIT < 2.66e-6)

    def test_impulse_state(self):
        t = np.array([-.04,.02,.05])
        v = np.array([.2,-.3,.5])
        x,dx = push(t,v)
        for s in (0.,.03,.1):
            pos = (x+s*(x+dx))*np.exp(-s)
            self.assertAlmostEqual(pos,push(t,v,1+s)[0])
        with self.assertRaises(ValueError):
            push(t,v,.08)

    def test_independent_solver(self):
        # Evolve complex fields and signed power with adaptive timesteps.
        initial = [.62,.04]
        eps, error = 1.e-4, .005
        def derivative(t,z):
            x,v,a,b,_ = z
            s = np.sqrt(2/DURATION)*np.sin(pi*t/DURATION)
            force = SELF*((1+eps)*abs(a)**2-(1-eps)*abs(b)**2)
            return [v,-x-2*v+force,SPEED*(s-a+1j*(error+x)*a),
                    SPEED*(s-b+1j*(error-x)*b),
                    s*((1+eps)*a.imag-(1-eps)*b.imag)]
        sol = solve_ivp(derivative,(0.,DURATION),[*initial,0j,0j,0j],method="DOP853",
                        atol=1.e-12,rtol=1.e-11)
        self.assertTrue(sol.success)
        _,v = stage(initial,cells=2048,epsilon=eps,common=error)
        self.assertLess(abs(sol.y[-1,-1]-v.sum()),2.e-8)

    def test_tree(self):
        _,b,c = tree([0.,1.,2.],[-1.]*3,[1.]*3,epsilon=-1.e-4,common=.005)
        target = np.array([[1.,-1.],[1.,-1.],[1.,1.]])
        np.testing.assert_allclose(b,target,atol=.003)
        np.testing.assert_allclose(c,-np.repeat(target,2,axis=1),atol=.003)

    def test_trace(self):
        np.testing.assert_array_equal(tidal(-11),[0.,0.])
        x,y = tidal(core=0.)
        self.assertTrue(x>2.8 and y<-2.8)
        from gravity_computer.emission import SCALE, WAVELENGTH
        from gravity_computer.impulse import LENGTH, X0
        r = np.hypot(90.,1.)
        u = 114**2-r*r
        pred = (u-1)/(4*r**3)-3*u/(8*r**5)
        self.assertAlmostEqual((x+y)/2,pred*SCALE*WAVELENGTH*LENGTH/(2*pi*X0))
