import unittest
import numpy as np
from gravity_computer.action import amplifier,budget


class TestAction(unittest.TestCase):
    def test_overlapping_filters(self):
        self.assertAlmostEqual(budget(2,.04,.8432)[0],1.)
        self.assertAlmostEqual(budget(2,0.,1.)[1],0.)
        for args in [(0,), (1,-.1), (1.,), (2,0.,float('nan'))]:
            with self.assertRaises(ValueError):
                budget(*args)

    def test_phase(self):
        for m in [1,2,7]:
            for phase in [False,True]:
                a,b = amplifier(m,phase=phase)
                np.testing.assert_allclose(a.T@a-b.T@b,np.eye(len(a)),atol=1e-14)
                np.testing.assert_allclose(a.T@b,b.T@a,atol=1e-14)
                np.testing.assert_allclose((a+b)[:m,0],1.)
                np.testing.assert_allclose((a-b)[:m,0],1. if phase else 1./m)
