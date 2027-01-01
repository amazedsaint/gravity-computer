import cmath
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import pi
from random import Random
import unittest

from gravity_computer.arms import (
    LEVEL, aligned, arm_bound, broadcast, compile_step, paths, quartet, route,
)
from gravity_computer.occupation import tracks


class ArmsTests(unittest.TestCase):
    def test_exact_agreement(self):
        for x,y,r in product((0,1,Q(24,25),Q(26,25)), repeat=3):
            v = tracks(x,y,r)[0]
            self.assertEqual(aligned(x,y,r),v)
            self.assertEqual(route(*map(broadcast, (x,y,r))),
                             (broadcast(v),broadcast(v)))

    def test_fork(self):
        one = broadcast(1)
        for a,b,c,d in product((0,1), repeat=4):
            left, right = route(broadcast(a),broadcast(b),one)
            for arm, peer in ((left,c), (right,d)):
                output = route(arm,broadcast(peer),one)
                self.assertEqual(output, (broadcast(1-(1-a*b)*peer),)*2)

    def test_topology(self):
        for m in (1,2,17):
            rows = paths(m)
            self.assertEqual(len(rows),20+16*m)
            self.assertEqual(len(set(rows)),len(rows))
            feeds = Counter((p.dest,p.terminal) for p in rows)
            self.assertEqual(len(feeds),24)
            for p in rows:
                self.assertLess(LEVEL[p.source],LEVEL[p.dest])
                self.assertIn(p.terminal,range(4))
                self.assertIn(p.mode,range(m))
            self.assertEqual(Counter(p.source for p in rows),
                             dict(U=1,V=1,W=6,P=4,N=4,T=4+8*m,S=8*m))
            self.assertEqual(sum(2*(LEVEL[p.dest]-LEVEL[p.source])-1 for p in rows),
                             20+32*m)

    def test_unaligned(self):
        x = (1j,1,1,1)
        y = (1,1j,1,1)
        r = (1,1,1j,1)
        self.assertEqual(quartet(*r),-1j)
        step = compile_step(x,y,r)
        self.assertEqual(step.inner,0)
        self.assertEqual(step.destinations,route(x,y,r))
        self.assertEqual(step.output,0)
        z = cmath.exp(1j*pi/3)
        self.assertAlmostEqual(aligned(z,1,1),0)
        self.assertAlmostEqual(compile_step((z,1,1,1),broadcast(1),broadcast(1)).output,1)

    def test_delay_weights(self):
        signals = tuple(map(broadcast, (0,0,1)))
        terms = (1,1j,-1)
        for bank in route(*signals,terms=terms):
            for v in bank:
                self.assertAlmostEqual(v,1j)
        # A path error in a cancelling pair reaches just one destination arm.
        errors = [0]*len(paths(2))
        errors[20] = Q(1,1000)
        left,right = route(*signals,terms=(1,-1),errors=errors)
        self.assertEqual(left,(Q(1,750),0,0,0))
        self.assertEqual(right,broadcast(0))

    def test_error_bounds(self):
        self.assertLess(arm_bound(0).worst,Q(277,10000))
        bound = arm_bound()
        self.assertLess(bound.empty,Q(2913,100000))
        self.assertLess(bound.occupied,Q(36,1000))
        self.assertLess(bound.worst+Q(1,250), Q(1,25))
        rng = Random(388)
        def phase():
            return cmath.exp(2j*pi*rng.random())
        def perturb(z, radius):
            return tuple(z + radius*phase() for _ in range(4))
        def run(a,b):
            return route(a,b,perturb(1,.001),
                         errors=[.0004*phase() for _ in paths()])
        for a,b,c,d in product((0,1),repeat=4):
            for _ in range(8):
                signals = run(perturb(a,.04),perturb(b,.04))
                for signal, peer in zip(signals,(c,d)):
                    link = tuple(z+.004*phase() for z in signal)
                    self.assertLess(max(abs(v-(1-a*b)) for v in link),.04)
                    target = 1-(1-a*b)*peer
                    for children in run(link,perturb(peer,.04)):
                        limit = bound.occupied if target else bound.empty
                        self.assertLess(max(abs(z-target) for z in children),limit)

    def test_validation(self):
        for m in (0,1.1,-4,True):
            with self.assertRaises(ValueError):
                paths(m)
        with self.assertRaises(ValueError):
            route(*map(broadcast,(0,1,1)),errors=(0,))
        with self.assertRaises(ValueError):
            arm_bound(Q(1,100))
        with self.assertRaises(TypeError):
            arm_bound(.0004)
        with self.assertRaises(ValueError):
            aligned(0,1,float("nan"))


if __name__ == "__main__":
    unittest.main()
