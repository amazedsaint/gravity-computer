import itertools
import unittest

import numpy as np

from gravity_computer.arms import aligned,broadcast
from gravity_computer.relay import Design, Kernel, Relay, normal_mask
from gravity_computer.vertex import line, RATIO, update, vertex


class ResonanceTest(unittest.TestCase):
    def test_all_inputs_on_elliptic_line(self):
        self.assertTrue(.004065878172545 < RATIO < .004065878172546)
        for a,b,c in itertools.product((0,1),repeat=3):
            actual = update(*(broadcast(line(x)) for x in (a,b,c)))
            self.assertLess(max(abs(x-y) for x,y in zip(actual,line(c*(1-a*b)))),2.e-14)

    def test_signed_complex_polynomial(self):
        f = [.8+1j, -.5j, 1+2j, -.4-.9j]
        target = f[0]*f[1]*(f[2]*f[3]).conjugate()
        vals = vertex(*(line(x) for x in f))
        np.testing.assert_allclose(vals,line(target),rtol=5.e-15)
        perturbed = update(*(broadcast(line(x)) for x in (.991+.01j,1j,.9999)))
        np.testing.assert_allclose(perturbed,line(aligned(.991+.01j,1j,.9999)),atol=5.e-15)

    def test_tilted_polarization(self):
        p,q = vertex(*[(1,1j*.005)]*4)
        self.assertLess(abs(q/p),.004106)
        p,q = vertex(*[(0,1)]*4)
        self.assertAlmostEqual(abs(q/p),256)

    def test_mask(self):
        with self.assertRaises(ValueError):
            Design(degree=3)
        w = normal_mask(np.array([-1.,0.,1.]))
        self.assertEqual(w[0],w[2])
        self.assertLess(abs(w[1]-1),1.e-12)
        kernel = Kernel()
        self.assertLess(abs(kernel(0)-1),2.e-15)
        self.assertLess(abs(kernel.origin-(.250394983565+.043447651184j)),1.e-11)
        self.assertEqual(kernel(20.),kernel(-20.))
        with self.assertRaises(ValueError):
            kernel(1e6)

    def test_fork(self):
        g = Relay(3)
        v = g.field([0,1,0])
        supply = broadcast(v)
        for a,b,c,d in itertools.product((0,1),repeat=4):
            left,right = g.fork(broadcast(a*v),broadcast(b*v),supply,gains=(1.0005,.9995))
            for parent,other in ((left,c),(right,d)):
                child = g.fork(parent,broadcast(other*v),supply)
                self.assertLess(np.max(abs(child[0][0]-(1-(1-a*b)*other)*v)),.002)
        with self.assertRaises(ValueError):
            g.fork(v,supply,supply)
        with self.assertRaises(ValueError):
            g.field([1,1])

    def test_nonperiodic_observation(self):
        g = Relay(3)
        v = broadcast(g.field([1,0,0]))
        zero = broadcast(g.field([0,0,0]))
        s = g.spectra(zero,zero,v)
        np.testing.assert_allclose(g.propagate(s)[::7],g.observe(s,g.x[::7]),atol=1.e-12)
        self.assertLess(abs(g.propagate(s)[-1]),.001)
