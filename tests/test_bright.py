"""Checks with independent matrix, transfer and angular formulations."""
from contextlib import redirect_stdout
import io
import json
import math
import unittest
import numpy as np
from scipy.integrate import quad
from gravity_computer import bright,dither
from gravity_computer.cli import main
from gravity_computer.energy import energy_unit
from gravity_computer.mounts import mounted_bath, SHELL_KG


class Bright(unittest.TestCase):
    def test_dither(self):
        for omega,damping,rate in [(1.,.02,1.0001),(100.,1.,.9999),(3.,.1,.95)]:
            a,_,_,f = mounted_bath(7,omega,omega**2/20,damping,[rate]*7)
            for hz in (.001,.005,.01,.1):
                s = 2j*math.pi*hz*math.sqrt(2300)
                q = np.linalg.solve(s*np.eye(42)-a,f[:,3]*math.pi/8)
                b = dither(hz,1e-5*omega**2,damping,rate)
                self.assertAlmostEqual(b.plate_urad,abs(q[18])*1e6,places=6)
                self.assertAlmostEqual(b.leakage_nrad,abs(q[4]-q[11])*1e9,places=6)
                self.assertAlmostEqual(b.phase_rad,np.angle(q[4]-q[11]),places=7)

    def test_nulls(self):
        for b in (dither(rate=1.),dither(0),dither(drive=0)):
            self.assertEqual(b.leakage_nrad,0)
            self.assertIsNone(b.phase_rad)
        self.assertGreater(dither(rate=1).plate_urad,1.)
        self.assertAlmostEqual(dither().leakage_nrad,.0870217069)

    def test_momentum(self):
        a,c,q,f = mounted_bath()
        m = np.repeat([1.,2/23,1.],7)
        np.testing.assert_allclose(m@f[21:],np.r_[np.zeros(7),np.ones(7)])
        np.testing.assert_allclose(a@c+c@a.T,-q,atol=1e-25)
        self.assertLess(max(np.linalg.eigvals(a).real),0)
        self.assertAlmostEqual(.4*SHELL_KG*(.1**5-.08**5)/(.1**3-.08**3),.023)

    def test_velocities(self):
        for n in (1,7,35):
            a,s,q,_ = mounted_bath(n,rates=np.linspace(.9999,1.0001,n))
            w,b,p = np.split(np.eye(3*n),3)
            j = np.vstack((w-p,b-p))
            for z,cap in zip((s,q,a@s@a.T),(5.2e-15,1.91e-13,2.3e-11)):
                self.assertLess(max(np.diag(j@z[3*n:,3*n:]@j.T)),cap)

    def test_angular_integral(self):
        r = .002
        a = 1-r*r
        for distance in (1000.,3e7,1e9,1e12):
            b = bright(distance,pump_j=energy_unit())
            z = b.scaled_shift*(1+r)*math.sqrt(2/(1+math.sqrt(a)))/math.sqrt(a)
            v = quad(lambda u:min(z,2/u),0.,1.,points=[min(1.,2/z)])[0]
            self.assertAlmostEqual(b.probe_ratio,8*math.pi**2*(1+r)*v/(math.sqrt(2)*a*a))

    def test_symbol(self):
        b = bright()
        self.assertAlmostEqual(b.signal_ratio/1e-28,1.24769494)
        self.assertAlmostEqual(b.probe_ratio/1e-29,1.433613685)
        self.assertEqual(bright(0).signal_ratio,0.)
        self.assertAlmostEqual(bright(1.e6).probe_ratio/b.probe_ratio,1/30)
        self.assertAlmostEqual(bright(pump_j=4*1.431e19).signal_ratio/b.signal_ratio,2.)
        self.assertAlmostEqual(bright(probe_j=4*1.431e19).signal_ratio/b.signal_ratio,2.)
        self.assertGreater(bright(3e9).signal_ratio,b.signal_ratio)

    def test_azimuth(self):
        for x,y in ((-.7,.4),(.8,.75),(-.2,-.6)):
            d = math.sqrt((1-x*x)*(1-y*y))
            q = quad(lambda v:1/(2-2*x*y-2*d*math.cos(v)),0,2*math.pi)[0]
            self.assertAlmostEqual(q,math.pi/abs(x-y))

    def test_ranges(self):
        for x in (-1.,math.inf,math.nan,True):
            self.assertRaises(ValueError,bright,x)
            self.assertRaises(ValueError,dither,x)
            self.assertRaises(ValueError,mounted_bath,7,x)
        self.assertRaises(ValueError,bright,radius=.003)
        self.assertRaises(ValueError,bright,pump_j=0.)
        self.assertRaises(ValueError,mounted_bath,7,rates=[1])
        self.assertRaises(ValueError,dither,rate=0)
        self.assertRaises(ValueError,dither,stiffness=0)

    def test_cli(self):
        for cmd,key in [('bright','probe_ratio'),('dither','leakage_nrad')]:
            with redirect_stdout(io.StringIO()) as f:
                main([cmd,'--json'])
            self.assertGreater(json.loads(f.getvalue())['result'][key],0)
