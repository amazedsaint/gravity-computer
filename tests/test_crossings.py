"""Independent checks of the two-stage coefficient and powered read budget."""
from contextlib import redirect_stdout
import io
import json
import math
import random
import unittest
import numpy as np
from gravity_computer import crossings, read_margin
from gravity_computer.cli import main
from gravity_computer.cubic import carriers, screens
from gravity_computer.energy import energy_unit
from gravity_computer.radiation import residual


class TwoCrossings(unittest.TestCase):
    def test_boundary(self):
        b = crossings(2.862e19)
        self.assertEqual(b.levels, 20)
        self.assertAlmostEqual(b.coefficient, 2953875951/8000000000)
        self.assertAlmostEqual(b.smaller_gain/1e-63, 2.356900396)
        self.assertAlmostEqual(b.unity_j/1e50, 5.895206396)
        self.assertEqual(crossings(b.unity_j).smaller_gain, 1.)
        self.assertEqual(crossings(0.).smaller_gain, 0.)

    def test_best_even_depth(self):
        for r in (1e-3, .00097, .000121, 1e-6, 1e-13):
            b = crossings(0.,radius=r)
            vals = [2*.0046*n+.01*2**(-n)/r for n in range(70)]
            self.assertEqual(b.levels, 2*vals.index(min(vals)))

    def test_combined_budget(self):
        rng = random.Random(55)
        b = crossings(energy_unit())
        for trial in range(200):
            p = [rng.random() for _ in range(6)] if trial else [2,2,1,1,1,1]
            ratio = b.coefficient*math.sqrt(p[0]*p[1]*min(p[2]*p[3],p[4]*p[5]))/sum(p)**2
            self.assertLessEqual(ratio,b.smaller_gain*(1+1e-14))
            if not trial:
                self.assertAlmostEqual(ratio,b.smaller_gain)
        self.assertAlmostEqual(crossings(energy_unit(),1800.).smaller_gain,4*b.smaller_gain)

    def test_off_shell(self):
        rng = np.random.default_rng(83)
        for side in (-1,1):
            for _ in range(4):
                k = carriers(side)
                k[:,1:] += rng.uniform(-.0005,.0005,(5,3))
                k[:,0] = np.sign(k[:,0])*np.linalg.norm(k[:,1:],axis=1)
                h = screens(k,side)
                a = residual(k,h,parent_mask=7,parent_inverse=0.)
                e = residual(k[:3],h[:3])
                f = residual(np.vstack([k[:3].sum(0),k[3:]]),np.stack([e,*h[3:]]))
                z = .3+.7j
                np.testing.assert_allclose(residual(k,h,parent_mask=7,parent_inverse=z),
                                           a+z*f,atol=2e-9,rtol=1e-10)

    def test_parameters(self):
        for bad in (0.,-1.,True,math.inf,math.nan):
            self.assertRaises(ValueError,crossings,1.,bad)
            self.assertRaises(ValueError,crossings,1.,radius=bad)
        self.assertRaises(ValueError,crossings,-1.)
        self.assertRaises(ValueError,crossings,1.,radius=.00101)
        self.assertRaises(ArithmeticError,crossings,1.,radius=1e-90)
        self.assertRaises(ArithmeticError,crossings,1e-250)

    def test_pointing(self):
        self.assertAlmostEqual(read_margin(),10.41539579)
        self.assertEqual(read_margin(.8),read_margin(-.8))
        self.assertGreater(read_margin(2.),10)
        self.assertLess(read_margin(3.),10)
        self.assertLess(read_margin(.8,250.),10)
        self.assertLess(read_margin(100.),0)
        for x in (101.,math.inf,math.nan,True):
            self.assertRaises(ValueError,read_margin,x)
        self.assertRaises(ValueError,read_margin,.8,-1.)

    def test_cli(self):
        for cmd in (['read','--skew-us','3'],['crossings']):
            with redirect_stdout(io.StringIO()) as f:
                main([*cmd,'--json'])
            val = json.loads(f.getvalue())['result']
            if cmd[0]=='read':
                self.assertFalse(val['sufficient'])
            else:
                self.assertEqual(val['levels'],20)
