from math import sqrt, log
from unittest import TestCase
import numpy as np
from gravity_computer import packet
from gravity_computer.handoff import cross_drive
from gravity_computer.shape import select, geometry, pair_norm, coupling


class ShapeTests(TestCase):
    def test_round_input(self):
        for i in [1,2]:
            step = select(np.eye(3),i)
            np.testing.assert_allclose(np.linalg.eigvalsh(step.precision),[1,3,3])
            self.assertAlmostEqual(step.round_overlap,sqrt(3)/2)
            self.assertAlmostEqual(step.norm_ratio,1/sqrt(3))
            self.assertAlmostEqual(step.peak,1.)

    def test_rotation(self):
        for i in [1,2]:
            for roll in [None,0,-.5,1]:
                u,v = geometry(i,roll)
                self.assertTrue((u.T@u==np.eye(3)).all())
                p = np.eye(3)
                for _ in range(12):
                    p = select(p,i,roll=roll).precision
                self.assertAlmostEqual(np.linalg.eigvalsh(p)[-1],25)

    def test_alternating(self):
        for arm in '12':
            self.assertAlmostEqual(packet(arm*64,alternate=False).widths[-1],1/sqrt(129))
            data = packet(arm*64)
            self.assertGreater(data.widths[-1],1/sqrt(12))
            self.assertLess(data.log_norm_ratio,32*log(.789910))

    def test_norm(self):
        self.assertEqual(pair_norm(-1),1)
        self.assertAlmostEqual(pair_norm(0),1/sqrt(3))
        self.assertLess(pair_norm(205/221),.789910)
        self.assertEqual(coupling(900,1e9,0,1),0)
        self.assertAlmostEqual(coupling(900,1e9,1j,1)/1e4,2.76653661569)

    def test_invalid(self):
        for path in ('','10',False,['1']):
            with self.assertRaises(ValueError):
                packet(path)
        for k in (np.zeros((3,3)),np.eye(2),np.eye(3)*1j,np.tri(3)):
            with self.assertRaises(ValueError):
                select(k,1)
        with self.assertRaises(ValueError):
            select(np.eye(3),0)
        with self.assertRaises(ValueError):
            pair_norm(1.1)

    def test_power(self):
        x,y = .00044,.000433436975
        self.assertAlmostEqual(cross_drive(x,y,powers=(.99,1.01)),12.828787,places=6)
        self.assertAlmostEqual(cross_drive(x,y,powers=(.98,.98)),.98**2*cross_drive(x,y))
        self.assertEqual(cross_drive(x,y,powers=(0,1)),0)
        self.assertLess(cross_drive(x,y,gains=(.9994,1.0006,1.0006,.9994)),0)

    def test_common(self):
        a = np.linspace(-.0007,.0007,51)
        np.testing.assert_allclose(cross_drive(a,a,powers=(.98,1.02)),0)
        with self.assertRaises(ValueError):
            cross_drive(a,a,gains=(1,-1,1,1))
        with self.assertRaises(ValueError):
            cross_drive(0,1)
