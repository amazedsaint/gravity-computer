import csv
from itertools import product
from pathlib import Path
import unittest
import numpy as np
from gravity_computer.carry import (prepare,logic,recover,program,TILE,COMPACT,
                                    BIAS,settled)
from gravity_computer.bar import response,pulse
from gravity_computer.bundle import disturbance


class TestCarry(unittest.TestCase):
    def test_records(self):
        with (Path(__file__).resolve().parents[1]/'results/carry.csv').open() as f:
            records = list(csv.DictReader(f))
        self.assertEqual(len(records),512)
        for w,r in zip(product(range(16),range(16),range(2)),records):
            self.assertEqual(tuple(int(r[k]) for k in ('a','b','cin')),w)
            labels = list(map(int,r['final_labels']))
            self.assertEqual(recover(labels),(*w,sum(w)))
            self.assertEqual(int(r['sum']),sum(w))
            self.assertGreater(float(r['read_over_bias']),.99)
            self.assertLess(float(r['write_error_rad']),.0001)
            self.assertLess(float(r['reset_rad']),1.e-10)
            self.assertLess(abs(float(r['work_J'])-float(r['heat_J'])),2.e-10)

    def test_schedule(self):
        for tile in [TILE,COMPACT]:
            for row in program(3,tile):
                self.assertTrue(all(i+1 not in row for i in row))
        words = list(product(range(8),range(8),range(2)))
        for tile in [TILE,COMPACT]:
            q = np.stack([prepare(3,*w,tile=tile) for w in words])
            ref,trace = logic(q,program(3,tile))
            stride = len(tile[0])-1
            for w,r in zip(words,ref):
                self.assertEqual(sum(int(x)<<i for i,x in enumerate(r[1::stride])),sum(w))
                if tile==TILE:
                    self.assertEqual(recover(r),(*w,sum(w)))
            count = np.unique(ref,axis=0,return_counts=True)[1].max()
            self.assertEqual(count,1 if tile==TILE else 12)

    def test_analog(self):
        words = [(1,0,1),(0,1,1),(1,1,1)]
        q = np.stack([prepare(1,*w) for w in words])
        y,x = settled(q,program(1))
        self.assertGreater(np.min(abs(x)),.99*BIAS)
        self.assertEqual([recover(t>0) for t in y],[(*w,sum(w)) for w in words])
        z,_ = settled(q,program(1),0.)
        self.assertFalse(np.array_equal(y>0,z>0))

    def test_invalid(self):
        for args in [(0,0,0),(1,-1,0),(2,1,4),(1,0,1,2)]:
            with self.assertRaises(ValueError):
                prepare(*args)
        q,_ = logic(prepare(2,1,3),program(2))
        for i in (0,1,8,-2,-1):
            corrupted = q.copy()
            corrupted[i] ^= True
            with self.assertRaises(ValueError):
                recover(corrupted)


class TestBar(unittest.TestCase):
    def test_free_limit(self):
        for t in (1.,2.,3.,4.):
            for orientation in (0.,.43):
                kw = dict(orientation=orientation,copies=6,imbalance=2.e-6)
                self.assertAlmostEqual(response(t,**kw)[0],disturbance(t,**kw),8)
        self.assertEqual(response(-1.),(0.,0.))
        self.assertEqual(response(2.,count=0.),(0.,0.))

    def test_front(self):
        self.assertLess(abs(sum(response(2.,imbalance=1e-6))),.005)
        self.assertGreater(abs(sum(response(2.,imbalance=3e-6))),.005)
        self.assertGreater(abs(sum(response(2.,speed=500.,imbalance=1e-6))),.005)
        with self.assertRaises(ValueError):
            response(1.,speed=0.)

    def test_echo(self):
        self.assertAlmostEqual(pulse(0),.5)
        self.assertAlmostEqual(pulse(np.pi),0.,places=7)
        for t,y in [(-1,0),(1,1),(4,-1),(7,1)]:
            self.assertAlmostEqual(pulse(t),y)
