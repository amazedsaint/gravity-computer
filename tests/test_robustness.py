import unittest
import numpy as np
from gravity_computer.thermal import N, bath, transition, risk
from gravity_computer.detuning import transfer, trim, W, PORTS, mismatch
from gravity_computer.exchange import STOP, SEED, POINT, depleted


class ThermalTests(unittest.TestCase):
    def test_stationary(self):
        a,c,q = bath(rates=np.linspace(.9999,1.0001,7))
        self.assertLess(np.linalg.norm(a@c+c@a.T+q)/np.linalg.norm(q),1e-12)
        self.assertEqual(a.shape,(2*N,2*N))

    def test_step(self):
        p,l = transition(.25)
        c = bath()[1]
        np.testing.assert_allclose(p@c@p.T+l@l.T,c,atol=1e-27)

    def test_windows(self):
        self.assertGreater(risk(4.)[1],0.)
        self.assertLess(risk(300.)[1],1e-22)
        self.assertGreater(risk(300.,allowance=.02)[1],.07)
        self.assertGreater(risk(300.,words=20)[1],risk(300.)[1])

    def test_invalid(self):
        for f in (lambda: risk(0.),lambda: bath(rates=[1.]*6),lambda: transition(-1.)):
            with self.assertRaises(ValueError):
                f()


class ShiftTests(unittest.TestCase):
    def test_gauge(self):
        p=np.array([1,-1,.5,2.5,-1.,1.])
        np.testing.assert_allclose(mismatch(p),0.)
        z=transfer(offsets=p)
        np.testing.assert_allclose(z,transfer()*np.exp(-1j*p*STOP),atol=1e-9,rtol=0.)

    def test_trim(self):
        np.testing.assert_array_equal(W.T@W,[[4,2],[2,4]])
        for x in (.646,SEED,.714):
            z = transfer(x,kappa=1.,offsets=trim(1.))
            y = transfer(x,kappa=1.,offsets=trim(1.),reduced=True)
            np.testing.assert_allclose(abs(z),abs(y),rtol=0.,atol=1e-8)
            self.assertLess(max(abs(abs(z[PORTS])-SEED)),.028)
        self.assertLess(abs(transfer(kappa=1.)[3]),.1)

    def test_overlap(self):
        np.testing.assert_allclose(transfer(delays=[0.,0.,0.]),depleted(STOP,SEED,POINT),
                                   rtol=0.,atol=1e-8)
        for i,j in ((1.,1.),(1.,-1.),(-1.,1.),(-1.,-1.)):
            z = transfer(.646,delays=[0.,i*.00009,j*.00009])
            self.assertLess(max(abs(abs(z[PORTS])-SEED)),.034)
        self.assertGreater(abs(transfer(delays=[0.,.05,-.05])[3]),.714)

    def test_invalid(self):
        for opts in (dict(offsets=[0]),dict(delays=[0.,0.,np.nan]),dict(duration=-1.)):
            with self.assertRaises(ValueError):
                transfer(**opts)
