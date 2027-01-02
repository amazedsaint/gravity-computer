import unittest
import numpy as np

from gravity_computer.balanced import (LEVEL, MASS, K, HALF_ADDER, initial,
                                       simulate, torque)
from gravity_computer.bundle import axes, disturbance, ports


class BalancedTest(unittest.TestCase):
    def test_geometry(self):
        self.assertAlmostEqual(torque([0.,LEVEL])[0]*1.e12,-97.23273055)
        self.assertAlmostEqual(torque([0.,-LEVEL])[0]*1.e12,97.23273055)
        self.assertAlmostEqual(torque([0.,LEVEL],np.full(8,.25))[0]*1.e12,0.)
        equal_source = np.stack([MASS,np.full(8,.25)])
        self.assertLess(torque([0.,.2],equal_source)[0]*1.e12,-42.)
        x = np.array([.23,.37,-.14])
        np.testing.assert_allclose(torque(x+np.pi/2),torque(x),atol=1.e-23,rtol=0)
        with self.assertRaises(ValueError):
            torque(x,pitch=.15)

    def test_loaded(self):
        words = initial()
        a,b = words[:,3],words[:,5]
        _,writes = simulate(words,HALF_ADDER)
        want = np.column_stack([a&b,a^b,a^b,a&b])
        np.testing.assert_allclose(writes[:,-4:],np.where(want,LEVEL,-LEVEL),
                                   atol=.00031,rtol=0)
        self.assertLess(np.max(abs(writes))*K,4.e-6)
        with self.assertRaises(ValueError):
            simulate(words,[{1:1,2:1}])

    def test_window(self):
        self.assertLess(abs(disturbance(4.06)),.0041)
        self.assertGreater(disturbance(4.06,imbalance=1.e-6),.005)
        self.assertGreater(disturbance(4.06,copies=6),.005)
        self.assertAlmostEqual(disturbance(1.,phi=.15),disturbance(1.,orientation=-.15))
        with self.assertRaises(ValueError):
            axes(copies=3)

    def test_output(self):
        for count in (0.,.1,.95,1.,1.05,1.9,2.,2.1):
            powers = ports(count,offset=.0001,phi=.15,radius=.31)
            self.assertAlmostEqual(sum(powers),1.)
            self.assertGreater(powers[round(count)],.970)
