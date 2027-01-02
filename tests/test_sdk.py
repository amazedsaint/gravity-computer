"""Public SDK and CLI, including installations without optional libraries."""
import io
import json
import subprocess
import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout
from math import nan

import gravity_computer as gc
from gravity_computer.cli import main


class SDK(unittest.TestCase):
    def test_reverse(self):
        run = gc.add(5, 3)
        self.assertEqual((run.result, run.bits(), run.width), (8, '1000', 3))
        self.assertEqual(len(run.trace.gates), 53)
        self.assertEqual(len(run.trace.recover()), 42)
        self.assertAlmostEqual(run.energy.residual, 0.)

    def test_carry(self):
        self.assertEqual(gc.add(0, 0).bits(), '00')
        for width in (4, 8, 16, 32):
            run = gc.add(2**width-1, 1, width=width)
            self.assertEqual(run.bits(), '1'+'0'*width)
            self.assertAlmostEqual(run.energy.residual, 0.)

    def test_validation(self):
        for x,y,n in [(False,1,2),(1,-1,None),(3,1,1),(1,1,33),(1.2,2,3)]:
            with self.assertRaises(ValueError):
                gc.add(x,y,width=n)
        for kw in [dict(length_m=-1),dict(seed=.1),dict(radius_m=nan),
                   dict(half_time_s=0),dict(length_m=1e18)]:
            with self.assertRaises(ValueError):
                gc.wave(**kw)
        for kw in [dict(beam_skew=-1),dict(wheel_urad=701),dict(reference_urad=nan)]:
            with self.assertRaises(ValueError):
                gc.balance(**kw)

    def test_balance(self):
        self.assertAlmostEqual(gc.balance().target_volts,.67411217)
        self.assertTrue(gc.balance().correct_sign)
        self.assertIsNone(gc.balance(0,0).correct_sign)
        self.assertFalse(gc.balance(detector_skew=0,beam_skew=-.01).correct_sign)
        self.assertLess(gc.balance(clip_first=True).target,10.)

    def test_receiver(self):
        z = gc.wave()
        self.assertTrue(z.inputs_in_band)
        self.assertAlmostEqual(z.overlap,.999819551,places=8)
        self.assertLessEqual(z.quadrature_difference,1e-9)
        self.assertFalse(gc.wave(length_m=1e13).inputs_in_band)
        self.assertTrue(gc.wave(radius_m=z.radius_m,half_time_s=z.half_time_s).inputs_in_band)

    def test_json(self):
        for args in (['add','5','3'],['balance','--clip-first'],['packet','12','--fixed'],['wave','--length-m','1e13']):
            out = io.StringIO()
            with redirect_stdout(out):
                main([*args,'--json'])
            data = json.loads(out.getvalue())
            self.assertEqual(data['experiment'],args[0])
            self.assertEqual(data['version'],gc.__version__)
            self.assertIn('parameters',data)
            self.assertIn('result',data)

    def test_bad_cli_input(self):
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as caught:
            main(['wave','--seed','nan'])
        self.assertEqual(caught.exception.code,2)

    def test_minimal(self):
        # No site packages are available with -S on the isolated checkout.
        def minimal(args):
            return subprocess.run([sys.executable,'-S','-m','gravity_computer',*args],
                                  text=True,capture_output=True)
        self.assertIn('Modal sum 8',minimal(['add','5','3']).stdout)
        self.assertIn('transport extra',minimal(['wave']).stderr)
