import unittest
from itertools import product
import numpy as np
from gravity_computer.torsion import (UNIT, BIAS, LEVEL, Line, packed_add,
                                      local_command, rows, torque)
from gravity_computer.recoil import response


class Torsion(unittest.TestCase):
    def test_sign(self):
        self.assertAlmostEqual(torque([0.,.2])[0]/UNIT,-.1845136772794)
        self.assertAlmostEqual(torque([-.2,0.])[1]/UNIT,.1845136772794)
        self.assertGreater(local_command(.44*BIAS,offset=-.1),.19990)

    def test_macros(self):
        words = np.array(list(product([False,True],repeat=4)))
        for op in ('nand','swap','copy'):
            bits = np.ones((len(words),21),bool)
            bits[:,4:17:4]=words
            expected = words.copy()
            if op=='swap':
                expected[:,1:3]=words[:,[2,1]]
            elif op=='nand':
                expected[:,2]=~(words[:,1]&words[:,2])
            else:
                expected[:,2]=words[:,1]
            line = Line.prepare(bits)
            for parity,gates in rows(4,1,op):
                sample=line.tick(parity,gates)
                self.assertGreater(np.min(abs(sample)),.44*BIAS)
            np.testing.assert_allclose(line.angle[:,4:17:4],
                np.where(expected,LEVEL,-LEVEL),atol=.00076,rtol=0)

    def test_gravity_off(self):
        line = Line.prepare([True]*5,gravity=0)
        line.tick(0,{2:1})
        self.assertGreater(line.angle[2],.199)

    def test_schedule(self):
        for w in (1,2,3,4):
            output,stats=packed_add(w)
            self.assertEqual(output,[sum(divmod(k,1<<w)) for k in range(1<<(2*w))])
            self.assertEqual(stats[0],4*(11*w+1)+5)

    def test_front(self):
        self.assertEqual(response(-11.),(0.,0.))
        for t in (210.,390.):
            for x,y in zip(response(t-1.e-6),response(t+1.e-6)):
                self.assertAlmostEqual(x,y,places=7)
        self.assertAlmostEqual(response(14+299792458/(2*np.pi*50000))[1],.026807,places=6)
        self.assertLess(response(4000.,850.)[0]*2.1,.003)

    def test_damped_flow(self):
        from scipy.linalg import expm
        for z in (.96, 1., 1.04, 1.3):
            matrix = np.array([[0., 1.], [-1., -2*z]])
            target = expm(3.7*matrix) @ [-.2, 0.]
            line = Line.prepare([True], gravity=0, damping=z, duration=3.7)
            np.testing.assert_allclose([line.angle[0]-.2, line.speed[0]], target,
                                       atol=1.e-15, rtol=0)
        with self.assertRaises(ValueError):
            Line.prepare([True], damping=-1.)
