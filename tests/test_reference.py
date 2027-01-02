import unittest
import numpy as np

from gravity_computer.yaw import fork, target, gravity, BIAS, LEVEL
from gravity_computer.exchange import (linear, depleted, generator, criterion, aligned_pumps,
                                       SEED, STOP, tree)


class ReferenceTest(unittest.TestCase):
    def test_reflection(self):
        q = np.linspace(-.3,.4,7)
        np.testing.assert_allclose(gravity(q),-gravity(-q),atol=1e-23)
        np.testing.assert_allclose(gravity(q),gravity(q[::-1])[::-1],atol=1e-23)

    def test_loaded_fork(self):
        x,y,r,_,_ = fork()
        self.assertGreater(np.max(abs(r)),BIAS)
        self.assertGreater(np.min(x*target()),.99*BIAS)
        self.assertLess(np.max(abs(y-LEVEL*target())),.001)

    def test_controls(self):
        for opts,bad in [({'coupling':0.},36),({'subtract':False},10)]:
            y = fork(**opts)[1]
            self.assertEqual(np.count_nonzero(y*target()<0),bad)

    def test_limits(self):
        for opts in [dict(step=0),dict(ratio=-1),dict(cycles=0)]:
            with self.assertRaises(ValueError):
                fork(**opts)


class ExchangeTest(unittest.TestCase):
    def test_signature(self):
        m = generator((.7,.8j,1+1j))
        eta = np.diag([-1.,1.,1.])
        np.testing.assert_allclose(eta@m,m.T.conj()@eta)
        self.assertGreater(criterion(generator()),0.)
        self.assertLess(criterion(generator((1,1.2,1.2))),0.)
        self.assertLess(abs(linear(1.)[1]),.25)
        self.assertGreater(abs(linear(1.,exchange=False)[1]),1.3)

    def test_depletion(self):
        pumps = aligned_pumps()
        z = depleted(STOP,SEED,pumps)
        np.testing.assert_allclose(z[[3,5]],SEED,atol=1e-9)
        np.testing.assert_allclose(abs(z[::2])**2+abs(z[1::2])**2,
                                   abs(pumps)**2+[SEED**2,0.,0.],atol=1e-9,rtol=0)
        for phase in [.7,2.]:
            w = depleted(STOP,SEED*np.exp(1j*phase),pumps)
            np.testing.assert_allclose(w[[3,5]],SEED*np.exp(-1j*phase),atol=1e-9)

    def test_relabel(self):
        stages = tree(-.714,3)
        self.assertEqual([len(y) for y in stages],[1,2,4,8])
        self.assertLess(np.max(abs(stages[-1]+SEED)),.005)
        with self.assertRaises(ValueError):
            tree(1,-1)
