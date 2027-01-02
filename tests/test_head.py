"""Check signs, inertia and singular values independently of the CLI."""
from contextlib import redirect_stdout
from io import StringIO
import json
from math import pi,sqrt,nan,inf
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import j0,j1
from gravity_computer import head,pilot_array
from gravity_computer.head import POST,VANE,SPIN,SHELL,BALLAST
from gravity_computer.cli import main


class HeadTests(unittest.TestCase):
    def test_glass(self):
        self.assertAlmostEqual(head().glass_mg,148.5088)
        self.assertAlmostEqual(POST+4*VANE,.0001485088)
        self.assertAlmostEqual(SPIN+.00268*SHELL/BALLAST,.00268,places=16)
        self.assertLess(head(diameter_um=150).clamp_mm,20)
        self.assertGreater(head().clamp_mm,20)

    def test_reflection(self):
        for j in range(7):
            self.assertEqual(head(site=j,imbalance=0).total_pnm,0)
            for a in [-394000,100,350,20000]:
                self.assertAlmostEqual(head(400,.3,j,a).total_pnm,-head(400,-.3,j,-a).total_pnm,places=10)

    def test_neutral(self):
        self.assertAlmostEqual(head().total_pnm,-115.48681907)
        for j in range(7):
            self.assertLess(head(site=j).total_pnm,-114)
        self.assertAlmostEqual(head(400).total_pnm,.8*head().total_pnm)

    def test_potential(self):
        w=.21+1e-18j
        a=np.arange(8)*pi/4+w
        x,y=.1*np.sin(a),.1*np.cos(a)
        dx=(np.arange(7)-3)*.25+.084
        r2=(dx[:,None]-x)**2+(.035-y)**2+.045**2
        U=-66.743*.5*np.sum(np.array([.45,.05]*4)/np.sqrt(r2))
        self.assertAlmostEqual(-U.imag/1e-18,head(yaw_urad=210000).total_pnm)

    def test_hardware_limits(self):
        for x in [True,-1,inf,nan,601]:
            self.assertRaises(ValueError,head,x)
        self.assertRaises(ValueError,head,site=True)
        self.assertRaises(ValueError,head,site=7)
        self.assertRaises(ValueError,head,imbalance=1.1)

    def test_norm(self):
        for s in [.1,.15,.6,1.,1.67,2]:
            self.assertAlmostEqual(pilot_array(s).self_energy,1-j0(s)**2-j1(s)**2,places=14)

    def test_gram(self):
        for size in [.15,.5,1.,2.]:
            x=pilot_array(size)
            def gram(k):
                return quad(lambda u:2*j1(u)**2*j0(k*u)/u,0,size,epsabs=1e-14)[0]
            d,b,h=gram(0),gram(10),gram(sqrt(300))
            g=np.array([[d,b,b,b],[b,d,h,h],[b,h,d,h],[b,h,h,d]])
            self.assertAlmostEqual(x.min_energy_lower,np.linalg.eigvalsh(g)[0],places=13)
            self.assertAlmostEqual(x.noise_gain_upper,1/sqrt(np.linalg.eigvalsh(g)[0]),places=7)
            self.assertGreater(x.affine_gain_upper,x.noise_gain_upper)

    def test_scale(self):
        a,b=pilot_array(.15),pilot_array(.15,450)
        self.assertEqual(a.radius_km*2,b.radius_km)
        self.assertEqual(a.center_ring,b.center_ring)
        self.assertLess(pilot_array(.15,899.1).radius_km,80000)

    def test_array_limits(self):
        for x in [.09,2.01,False,inf,nan]:
            self.assertRaises(ValueError,pilot_array,x)
        self.assertRaises(ValueError,pilot_array,.2,0)

    def test_cli(self):
        for args,field,value in [(['head','--imbalance','0'],'total_pnm',0.),
                                 (['array','--size','.15'],'affine_gain_upper',136.8685445)]:
            buf=StringIO()
            with redirect_stdout(buf):
                main([*args,'--json'])
            self.assertAlmostEqual(json.loads(buf.getvalue())['result'][field],value,places=6)
