from fractions import Fraction as F
import unittest
import numpy as np
from gravity_computer.handoff import (
    TWISTS, PORTS, ROLL, branch, layout, shell, turn, contrast, sensor,
)


class HandoffTests(unittest.TestCase):
    def test_frames(self):
        frames,cells = layout(TWISTS,2)
        self.assertEqual((len(frames),len(cells)),(36,7))
        for f in frames:
            np.testing.assert_array_equal(f.T@f,np.eye(3))
            np.testing.assert_array_equal(np.cross(f[:,0],f[:,1]),f[:,2])
        for t,phase in zip(TWISTS,np.exp(2j*ROLL)):
            c,s,_ = turn(F(t))[:,0]
            self.assertAlmostEqual(complex(c,s)**2,phase)

    def test_empty_and_extra_channels(self):
        self.assertEqual(shell(TWISTS),([],F(72576,3453125)))
        self.assertEqual(len(shell(TWISTS,2)[0]),2)
        self.assertFalse(shell((F(2,3),2),2)[0])
        with self.assertRaises(ValueError):
            shell((-3,1))

    def test_actual_seeds(self):
        a,b,c = branch()
        np.testing.assert_allclose(b,np.exp(2j*ROLL)*a[PORTS])
        np.testing.assert_allclose(b,[.67900260,.67971446],atol=1e-8)
        self.assertTrue(np.all(abs(abs(c[:,PORTS])-.68)<.002))

    def test_phase_error(self):
        c = branch(.69)[2][:,PORTS]
        d = branch(.69j,errors=(.03,-.03))[2][:,PORTS]
        np.testing.assert_allclose(d,1j*c*np.exp(1j*np.array([[-.06],[.06]])),atol=1e-10)
        with self.assertRaises(ValueError):
            branch(errors=(.2,))

    def test_dark_slew(self):
        self.assertEqual(contrast(np.pi/8),0.)
        angles = np.linspace(-.001,.001,99)
        np.testing.assert_allclose(contrast(angles),-contrast(-angles))
        self.assertLessEqual(abs(sensor(angles,-angles)).max(),20.)

    def test_gain(self):
        x = np.linspace(-.0007,.0007,101)
        q = .675*9.723e-6
        self.assertGreater(sensor(x[1:],x[1:]-q,skew=-.00002).min(),12.8)
        self.assertLess(sensor(.00044,.00044-q,skew=-.01),0)
