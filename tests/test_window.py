import unittest
import numpy as np
from gravity_computer.packet_link import overlap, feed
from gravity_computer.beam_swap import block, track
from gravity_computer.handoff import sensor


class WindowTests(unittest.TestCase):
    def test_quadrature(self):
        for kw in ({},{'length':1e13},{'delay':.0001},{'time':2},{'radius':3}):
            a = overlap(**kw,n=48)
            b = overlap(**kw,method='spectrum',n=64)
            self.assertLess(abs(a-b),1e-10)
            self.assertLess(abs(a),1.)

    def test_far(self):
        self.assertGreater(overlap(n=48).real,.9993)
        self.assertLess(abs(overlap(length=1e13,n=48)),.24)

    def test_clock(self):
        a,b = overlap(n=48),overlap(delay=.0001,n=48)
        self.assertAlmostEqual(abs(a),abs(b),places=8)
        self.assertAlmostEqual(np.angle(b/a),-2*np.pi*.09,places=6)

    def test_inputs(self):
        for kw in ({'time':0},{'n':-1},{'length':-1},{'radius':np.nan},{'method':'x'}):
            with self.assertRaises(ValueError):
                overlap(**kw)

    def test_feed(self):
        for x in (.646,.714):
            incoming,out = feed(x,n=48)
            self.assertTrue(np.all(abs(abs(incoming)-.68)<.034))
            self.assertTrue(np.all(abs(abs(out)-.68)<.034))

    def test_exchange(self):
        w = np.array([440.,170.,-400.])*1e-6
        r = w-6.563025e-6
        np.testing.assert_allclose(track(w,r),sensor(w,r))
        self.assertLess(block(w[0],r[0],clip_first=True)[1],8)

    def test_pedestal(self):
        p = .001+.0001*np.arange(4)
        self.assertAlmostEqual(block(0.,0.,pedestal=p)[1],0.)
        self.assertAlmostEqual(block(0.,0.,pedestal=p*p)[1],.000125)

    def test_beam_error(self):
        w,r = 440e-6,433.436975e-6
        self.assertLess(block(w,r,beam_skew=-.01)[1],0)
        with self.assertRaises(ValueError):
            block(w,r,pedestal=np.nan)
