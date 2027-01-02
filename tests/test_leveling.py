from contextlib import redirect_stdout
import io
import json
import math
import unittest
import numpy as np
from gravity_computer import leveling, passband
from gravity_computer.cli import main
from gravity_computer.energy import energy_unit


class Installation(unittest.TestCase):
    def test_budget(self):
        b=leveling()
        self.assertEqual(b.reserved_pnm,10.612)
        self.assertEqual(b.remaining_pnm,3.9725)
        self.assertTrue(b.within_allowance)
        self.assertFalse(leveling(tilt_urad=5).within_allowance)
        self.assertEqual(leveling(0,0,0).reserved_pnm,.6)

    def test_imbalance(self):
        b=leveling(tilt_urad=60)
        self.assertAlmostEqual(b.weight_pnm,117.68)
        self.assertEqual(leveling(swap_mg=0).weight_pnm,0.)
        self.assertEqual(leveling(tilt_urad=0).weight_pnm,0.)
        t=np.linspace(0,.4,40)
        tau=.2e-6*9.80665*np.sin(60e-6)*np.cos(t)*1e12
        self.assertTrue(np.all(tau<=b.weight_pnm))

    def test_trim(self):
        b=leveling(tilt_urad=60,common_trim=True)
        self.assertEqual(b.residual_weight_pnm,9.181)
        self.assertEqual(b.remaining_pnm,1.2765)
        self.assertEqual(b.mount_remaining_pnm,78.193)
        self.assertTrue(b.within_allowance)
        self.assertFalse(leveling(tilt_urad=70,common_trim=True).within_allowance)
        self.assertRaises(ValueError,leveling,common_trim=1)

    def test_monotone(self):
        for i in range(3):
            x=[2.,3.,1.]
            x[i]*=1.01
            self.assertLess(leveling(*x).remaining_pnm,leveling().remaining_pnm)

    def test_interference(self):
        self.assertAlmostEqual(passband().relative_energy*1e31,1.366511144)
        self.assertAlmostEqual(passband(3600).relative_energy*1e29,6.720397692)
        self.assertEqual(passband(3600).relative_energy,passband(1e6).relative_energy)
        self.assertEqual(passband(10).first_null_hz,.1)
        for sec in (.001,1.,3600.):
            b=passband(sec,energy_unit(),2.)
            self.assertEqual(b.energy_j,2*b.relative_energy)

    def test_variation(self):
        omega=np.linspace(.998,1.002,150001)
        for seconds in (.01,1.,60.,500.):
            weight=omega*np.sinc(900*seconds*(omega-1))**2
            self.assertLess(np.sum(abs(np.diff(weight))),.004+1.002*(math.exp(2)-5))
            self.assertLess(np.max(abs(np.diff(weight)/np.diff(omega))),
                            1+1.002*2*np.pi*900*seconds/3)

    def test_phase_counterexample(self):
        h=np.array([1.,1j])/math.sqrt(2)
        def integrate(t):
            return abs(np.sum(h*np.exp(-1j*np.array([.999,1.001])*t)))**2/2
        self.assertAlmostEqual((integrate(.01)-integrate(-.01))/.02,.001)

    def test_units(self):
        for x in (False,-1.,float('nan'),float('inf')):
            self.assertRaises(ValueError,leveling,x)
            self.assertRaises(ValueError,passband,x)
        self.assertRaises(ValueError,leveling,swap_mg=101)
        self.assertRaises(ValueError,passband,radius=.003)
        self.assertRaises(ValueError,passband,0.)

    def test_cli_json(self):
        for command,field in [('leveling','geometry_pnm'),('passband','relative_energy')]:
            with redirect_stdout(io.StringIO()) as buf:
                main([command,'--json'])
            self.assertGreater(json.loads(buf.getvalue())['result'][field],0)
