"""Independent checks of bridge timing, exponents and logical path counts."""
from fractions import Fraction as Q
from itertools import product
from math import floor
import unittest

from gravity_computer.arms import LEVEL, arm_bound, paths
from gravity_computer.bridge import hierarchy_floor, plan, relative_error


class BridgeTests(unittest.TestCase):
    def test_matching_and_limits(self):
        for s, lam in product((8, 9, 249, 250, 1000, 10**32), (2, 3, 11, 100, 10**30)):
            p = plan(s, lam, 100*lam)
            i = Q(1, p.D)
            full = 4*p.a+2-2*i
            self.assertEqual(p.a, Q(244*s, 1000))
            self.assertEqual(full, p.emission)
            self.assertEqual(p.n*p.t, 2*s)
            self.assertTrue(Q(7, 10) <= p.t*lam <= Q(4, 5))
            self.assertTrue(lam <= p.chain_rate <= p.front_rate <= 2*lam)
            for rate, gain in ((p.front_rate, 0), (p.chain_rate, p.gain)):
                self.assertEqual(p.t-(rate*p.t-1)-2*i, gain)
                self.assertTrue(0 <= 2*gain <= p.t)
            self.assertEqual(full-p.n*p.gain, p.a)
            cap = (1-2*i)/(2*lam-1)
            self.assertLess((p.minimum-1)*cap, full-p.a)
            self.assertGreaterEqual(p.minimum*cap, full-p.a)
            self.assertLessEqual(p.minimum, p.n)
            g, t, rate = p.tight_chain()
            self.assertTrue(Q(2, 5) <= lam*t <= 2)
            self.assertTrue(lam <= rate <= 2*lam)
            self.assertEqual(t-(rate*t-1)-2*i, g)
            self.assertEqual(t, 2*g)
            self.assertGreaterEqual((rate*t-1)*lam, Q(1, 10))
            self.assertEqual(g*p.minimum, full-p.a)

    def test_fractional_schedule(self):
        p = plan(9, 3, 302)
        for k in (1/p.t, Q(99, 17), Q(100001, 3), Q(10**50, 11)):
            for layers in (1, 2, 3):
                rows = p.clock(k, layers)
                self.assertEqual(sum(count for _, count in rows), 2*p.n*layers)
                self.assertEqual(sum(delay*count for delay, count in rows),
                                 floor(4*p.S*layers*k))
                for delay, _ in rows:
                    self.assertLess(abs(delay-p.t*k), 1)
                    self.assertTrue(Q(1, 10*p.Lam) <= delay/k <= Q(10, p.Lam))
            cuts = [floor(j*p.t*k) for j in range(8*p.n+1)]
            for layer in range(5):
                self.assertEqual(p.boundary(k, layer), cuts[2*p.n*layer])
            direct = p.boundary(k, 4)-p.boundary(k, 2)
            via = sum(p.boundary(k, j+1)-p.boundary(k, j) for j in (2, 3))
            self.assertEqual(direct, via)

    def test_cost_against_netlist(self):
        p = plan(1000, 100, 10**6)
        for modes in (1, 2, 9):
            edges = paths(modes)
            cost = p.cost(modes)
            self.assertEqual(len(edges), cost.paths)
            sockets = {(e.dest, e.terminal) for e in edges}
            self.assertEqual(len(sockets), cost.receiving_terminals)
            self.assertEqual(p.n*len(sockets), cost.private_bridges)
            front = sum(p.path(LEVEL[e.dest]-LEVEL[e.source])[0] for e in edges)
            self.assertEqual(front, cost.front_visits)
            self.assertEqual(p.cost(modes, True).front_visits, 3*front)
        self.assertEqual(hierarchy_floor(1000), 734*(10**27-1)+1)
        self.assertLessEqual(hierarchy_floor(1000), plan(1000, 10**27, 10**40).minimum)
        self.assertEqual(p.minimum, 146067)
        self.assertEqual(p.n, 250000)
        self.assertEqual(p.clock(20_000_000), ((160000, 500000),))
        self.assertEqual(p.boundary(20_000_000, 8), 640_000_000_000)
        self.assertEqual(p.slots(249994, 5), 0)
        self.assertEqual(p.cost(1, True).private_bridges, 18_000_000)

    def test_calibration(self):
        u = Q(4, 10**7)
        gamma = relative_error(u, u)
        self.assertLess(gamma, Q(801, 10**9))
        self.assertLess(arm_bound(gamma).worst, Q(4, 100))
        self.assertEqual(relative_error(0, 0), 0)

    def test_invalid_inputs(self):
        for args in ((1, 10, 1000), (8, 3, 301), (8, 3, 298), (8, 1, 100),
                     (True, 2, 200), (8, 2.5, 300)):
            with self.assertRaises(ValueError):
                plan(*args)
        p = plan(8, 2, 200)
        for fn, args in ((hierarchy_floor, (0,)), (p.path, (0,)), (p.cost, (False,)), (p.slots, (p.n,)),
                         (p.boundary, (10, -1)), (p.clock, (Q(1, 10),)),
                         (relative_error, (1, 0)), (relative_error, (0, -1))):
            with self.assertRaises(ValueError):
                fn(*args)
        with self.assertRaises(TypeError):
            p.clock(10.0)


if __name__ == "__main__":
    unittest.main()
