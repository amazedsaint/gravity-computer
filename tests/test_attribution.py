from math import pi
import unittest
import numpy as np

from gravity_computer.controls import (DRIVE, MATCH, SWAP, WEIGHT, cross, estimate,
                                       interactions, pair, signature)
from gravity_computer.radar import paired_arm, radar
from gravity_computer.recoil import KAPPA
from gravity_computer.torsion import torque


class Attribution(unittest.TestCase):
    def test_charge(self):
        angles = np.array([[-.12,.2],[.1,-.2],[0.,.2]])
        np.testing.assert_allclose(torque(angles,interactions([MATCH,-MATCH],False)),
                                   torque(angles),rtol=1.e-14,atol=0)
        np.testing.assert_allclose(torque(angles,interactions([MATCH,MATCH])),0.)
        self.assertAlmostEqual(pair(.2)*1e12,torque(angles)[2,0]*1e12)
        with self.assertRaises(ValueError):
            interactions([np.nan])

    def test_reversal(self):
        self.assertAlmostEqual(signature()*1e12,-76.4993214,places=6)
        self.assertLess(abs(signature(contrast=0)),1.e-25)
        self.assertGreater(abs(cross(.2,1,contrast=0)),3.e-11)
        t = np.arange(8)
        self.assertEqual(estimate(9*DRIVE+t**2+SWAP*(9-7*t)),0.)
        self.assertEqual(estimate(4*WEIGHT),4.)
        with self.assertRaises(ValueError):
            estimate([0.]*7)

    def test_clock(self):
        self.assertEqual(radar(-12.),0.)
        for t in (-10.,210.,390.):
            with self.assertRaises(ValueError):
                radar(t)
        with self.assertRaises(ValueError):
            radar(14.,arm=.04)
        self.assertAlmostEqual(radar(14.+1/KAPPA),.05272161483,places=9)

    def test_angular(self):
        t = 14+1/KAPPA
        for n,number,inside in ((6,1,False),(7,1,True),(7,2.1,False),(8,2.1,True)):
            values = [paired_arm(0.,pi*j/n,t) for j in range(n)]
            self.assertEqual(bool(abs(number*np.mean(values))<.005),inside)
        for mode in (2,4):
            x,y = (radar(t,850.,epsilon=1.e-5,mode=mode,orientation=o)
                   for o in (0.,pi/2))
            self.assertEqual(abs((x+y)/2)<.005,mode==2)
