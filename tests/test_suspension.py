from contextlib import redirect_stdout
import io
import json
import math
import unittest
import numpy as np
from scipy.linalg import eigh
from gravity_computer import suspension, pilot_clock
from gravity_computer.cli import main


class SuspensionTests(unittest.TestCase):
    def test_loaded_geometry(self):
        q=suspension()
        self.assertAlmostEqual(q.length_m,.1540730303)
        self.assertAlmostEqual(q.stress_mpa,1379.76335966,places=6)
        self.assertLess(suspension(diameter_um=161).clearance_mm,0)

    def test_limits(self):
        for v in (-1,False,math.inf,math.nan):
            self.assertRaises(ValueError,suspension,v)
            self.assertRaises(ValueError,pilot_clock,v)
        self.assertRaises(ValueError,suspension,decay_per_s=0)
        self.assertRaises(ValueError,pilot_clock,1.1)
        self.assertRaises(ValueError,pilot_clock,patch_mrad=.11)
        self.assertRaises(ValueError,pilot_clock().delay,[0,1,2])
        self.assertRaises(ValueError,pilot_clock().delay,[1,1,1,math.nan])

    def test_static(self):
        q=suspension(0,12.)
        self.assertAlmostEqual(q.hub_nm,12.)
        self.assertEqual(q.rock_urad,0)
        self.assertEqual(q.dipole_pnm,0)
        self.assertEqual(suspension(swap_mg=0).dipole_pnm,0)
        self.assertEqual(suspension(base_nm=0).hub_nm,0)

    def test_modes(self):
        for diameter in (135,150,170):
            q=suspension(diameter_um=diameter)
            b=q.bend_mm*.001
            m=.00268/.4*(.1**3-.08**3)/(.1**5-.08**5)
            mass=np.diag([2.,.013])+m*np.outer([1.,.75],[1.,.75])
            force=9.80665*(2+m)
            # All allowed lengths exceed 200 bending lengths.
            spring=force/(q.length_m-2*b)*np.outer([1.,-b],[1.,-b])
            spring[1,1]+=force*b+.75*9.80665*m
            hz=np.sqrt(eigh(spring,mass,eigvals_only=True))/(2*np.pi)
            np.testing.assert_allclose(hz,[q.low_hz,q.high_hz],rtol=2e-13)
            for f in (.03,*hz,2.):
                s=2j*np.pi*f
                resp=np.linalg.solve(spring+mass*(s*.1+s*s),spring[:,0]+s*.1*mass[:,0])
                y=suspension(f,diameter_um=diameter)
                self.assertAlmostEqual(abs(resp[0]),y.hub_nm)
                self.assertAlmostEqual(abs(resp[1])/1000,y.rock_urad)
                self.assertAlmostEqual(.0002*abs(s*s*resp[0]+9.80665*resp[1]),y.dipole_pnm)

    def test_clock(self):
        for rho in (0,.04,.1):
            mu=math.cos(rho*.0005)**2
            def vector(t,p):
                return np.array([1.,np.sin(t)*np.cos(p),np.sin(t)*np.sin(p),-np.cos(t)])
            rays=np.array([vector(0,0)]+[vector(.001,j*2*np.pi/3) for j in range(3)])
            rays[:,1:]*=mu
            for t in np.linspace(0,1,7):
                for p in range(0,360,9):
                    clock=pilot_clock(t,p,rho)
                    np.testing.assert_allclose(clock.weights@rays,vector(.001*t,math.radians(p)),atol=2e-15)
                    self.assertLess(clock.gain,1.671)
                    self.assertLess(np.linalg.norm(clock.weights),1.006)

    def test_clock_readings(self):
        clock=pilot_clock()
        self.assertAlmostEqual(clock.delay([1,2,3,4]),1.99)
        self.assertAlmostEqual(clock.delay([4]*4),4.)
        self.assertAlmostEqual(pilot_clock(0,0,0).delay([2,4,5,6]),2)
        self.assertEqual(pilot_clock(1,-300),clock)

    def test_no_three(self):
        # The affine functions 1 and cos(theta) agree on the ring after rescaling.
        t=.001
        self.assertGreater(1-math.cos(t),4.999e-7)
        self.assertLess(abs(sum(pilot_clock(1,60,0).weights[1:])-1),1e-12)

    def test_cli(self):
        for args,key in [(['suspension'],'hub_nm'),(['pilots','--delays-ns','1','2','3','4'],'delay_ns')]:
            with redirect_stdout(io.StringIO()) as buf:
                main([*args,'--json'])
            self.assertGreater(json.loads(buf.getvalue())['result'][key],0)
