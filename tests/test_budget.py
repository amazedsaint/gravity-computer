import io
import json
from contextlib import redirect_stdout
from math import inf,nan
from unittest import TestCase
import numpy as np
from gravity_computer import transfer_bound,from_energy,sample
from gravity_computer.budget import evolve
from gravity_computer.cli import main
from gravity_computer.handoff import cross_drive


class BudgetTests(TestCase):
    def test_cutoffs(self):
        for standard,x,n,d,q in [(False,280,12810,650183,252),(True,1792,168504,56334493,504)]:
            b = transfer_bound(1/x,standard=standard)
            self.assertAlmostEqual(b.link,n/d)
            self.assertAlmostEqual(b.terminal,q/d)
            self.assertIsNone(transfer_bound(1/(x-1),standard=standard).link)

    def test_physical(self):
        a = from_energy(4.77e18,900,1e9)
        b = from_energy(4.77e18,900,2e9)
        self.assertAlmostEqual(a.terminal*1e74,7.844339969)
        self.assertAlmostEqual(a.link/b.link,4)
        self.assertAlmostEqual(a.terminal/b.terminal,16)

    def test_inputs(self):
        for x in [-.1,nan,inf,True]:
            with self.assertRaises(ValueError):
                transfer_bound(x)
        for kw in [dict(weight=-1),dict(ripple=2),dict(exposure_us=-1),dict(phase_rad=nan)]:
            with self.assertRaises(ValueError):
                sample(**kw)
        with self.assertRaises(ValueError):
            from_energy(1,0,1)

    def test_no_source(self):
        for kw in [dict(seed=0.),dict(load=False)]:
            actions,_ = evolve(.01,nodes=12,steps=8,**kw)
            np.testing.assert_array_equal(actions[[8,10,13,15]],0)
        self.assertGreater(actions[3],0)

    def test_invariants(self):
        a,d = evolve(.01,nodes=16,steps=16)
        self.assertLess(d,1e-7)
        # Shared action passes from each H slot to its matching terminal.
        b,_ = evolve(0,nodes=16,steps=16)
        for i in [7,9,12,14]:
            self.assertAlmostEqual(a[i]+a[i+1],b[i],places=7)

    def test_timing(self):
        self.assertLess(sample(paired=False),0)
        self.assertAlmostEqual(sample(),cross_drive(440e-6,433.436975e-6))
        self.assertAlmostEqual(sample(440,440),0.)
        self.assertLess(sample(440,440,paired=False),-15)
        self.assertAlmostEqual(sample(exposure_us=90.,nodes=8),sample(exposure_us=90.,nodes=32))

    def test_record(self):
        for args in [['budget','--energy-j','1e70'],['sample','--single']]:
            buf = io.StringIO()
            with redirect_stdout(buf):
                main([*args,'--json'])
            r = json.loads(buf.getvalue())['result']
            if args[0]=='budget':
                self.assertIsNone(r['terminal'])
            else:
                self.assertLess(r['target_volts'],0)
