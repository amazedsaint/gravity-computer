"""Independent geometry, covariance and clock checks."""
from contextlib import redirect_stdout
from io import StringIO
import json
import math
import unittest
import numpy as np
from gravity_computer import forward_bound, forward_symbols, line_budget
from gravity_computer.carry import program
from gravity_computer.cli import main
from gravity_computer.energy import energy_unit
from gravity_computer.thermal import line_bath


class Transfer(unittest.TestCase):
    def test_clock(self):
        for width in (4,5,8,16):
            b = line_budget(width,3)
            rows = program(width)
            self.assertEqual(b.writes,3*sum(map(len,rows)))
            self.assertEqual(b.slots,4792*b.writes)
            self.assertAlmostEqual(b.hours*3600,3*34*(2+2*len(rows))*math.sqrt(2300))
            for row in rows:
                self.assertTrue(all(0<i<b.wheels-1 and i+1 not in row for i in row))

    def test_line_geometry(self):
        for width in (4,7,23,56):
            b = line_budget(width)
            x = np.linspace(-b.span_m/2,b.span_m/2,b.wheels)
            self.assertEqual(b.orbital_kg_m2,4*(x@x))
            self.assertLessEqual(.025*b.wheels/b.frame_kg_m2,.000875)
        self.assertEqual(line_budget().frame_kg_m2,1000)
        self.assertAlmostEqual(line_budget().continuous_light_j,148.38302733)

    def test_risk(self):
        self.assertTrue(line_budget().sufficient)
        self.assertFalse(line_budget(skew_us=3.).sufficient)
        self.assertAlmostEqual(line_budget().guard_risk/1e-21,4.8336)
        self.assertAlmostEqual(line_budget(10**6,10**12).guard_risk,.0012084)
        self.assertAlmostEqual(line_budget(words=2).guard_risk/line_budget().guard_risk,2)

    def test_stationary(self):
        for n in (35,43):
            j = line_budget((n-3)//8).frame_kg_m2
            a,s,q = line_bath(n,j,rates=np.linspace(.9999,1.0001,n))
            np.testing.assert_allclose(a@s+s@a.T,-q,atol=1e-26)
            i = np.s_[2*n+1:-1]
            for z,cap in zip((s,q,a@s@a.T),(4.8e-15,1.92e-14,2.4e-14)):
                self.assertLess(max(z.diagonal()[i]),cap)
            self.assertAlmostEqual(s[-1,-1]/s[0,0],.023/j)

    def test_recoil(self):
        # Random COM scatterings with small boosts. No equal-energy restriction.
        rng = np.random.default_rng(72)
        r = .002
        for _ in range(150):
            b = rng.uniform(-.0003,.0003,3)
            g = 1/math.sqrt(1-b@b)
            t = rng.uniform(-.0008,.0008,2)
            u,v = np.array([0.,0.,1.]),np.r_[t,math.sqrt(1-t@t)]
            legs = np.array([u,-u,v,-v])
            p = legs+(g+g*g/(1+g)*(legs@b))[:,None]*b
            w = np.linalg.norm(p,axis=1)
            n = p/w[:,None]
            self.assertLess(max(np.linalg.norm(p-[u,-u,u,-u],axis=1)),r)
            self.assertLessEqual(abs(w[3]-w[1]),1.003*r*np.linalg.norm(n[0]-n[2]))

    def test_budget(self):
        b = forward_bound()
        self.assertAlmostEqual(b.smaller_gain/1e-29,3.994748902)
        self.assertAlmostEqual(b.relative_energy/1e-34,1.446253587)
        self.assertAlmostEqual(forward_bound(energy_unit()).smaller_gain,125/math.sqrt(2))
        self.assertEqual(forward_bound(radius=.001).relative_energy,b.relative_energy/4)
        self.assertEqual(forward_bound(b.unity_j).smaller_gain,1)
        self.assertEqual(forward_bound(0).relative_energy,0)
        for both in [False, True]:
            limit = forward_symbols(2.862e19,both=both)/b.smaller_gain
            x = np.linspace(0,1,3001)
            factors = np.sqrt(4*x*(1-x)+both*x*x)
            self.assertAlmostEqual(limit,max(factors))
        self.assertRaises(ValueError,forward_symbols,1.,both=1)

    def test_invalid(self):
        for x in (-1,0,.0021,True,math.inf,math.nan):
            self.assertRaises(ValueError,forward_bound,radius=x)
            self.assertRaises(ValueError,line_budget,width=x)
        self.assertRaises(ValueError,line_budget,3)
        self.assertRaises(ValueError,line_budget,4,0)
        self.assertRaises(ValueError,line_bath,35,0)
        self.assertRaises(ValueError,line_bath,35,1000,rates=np.ones(7))
        self.assertRaises(ValueError,forward_bound,-1)
        self.assertRaises(ArithmeticError,forward_bound,1e-300)

    def test_cli(self):
        for name,key in [('line','slots'),('forward','unity_j')]:
            with redirect_stdout(StringIO()) as f:
                main([name,'--json'])
            self.assertGreater(json.loads(f.getvalue())['result'][key],0)
