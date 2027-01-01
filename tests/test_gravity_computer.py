"""Independent decoding, clock, reversibility and energy checks."""

import unittest
from collections import Counter
from dataclasses import replace
from itertools import product
from math import dist, fsum
from unittest.mock import patch

from examples.scaling import prediction
from gravity_computer import (
    Circuit, N, Pulse, add_unsigned, cascade, compile_nand, encode, half_adder,
    nand, xor,
)


def rails(p):
    return p.zero, p.one


class GateTests(unittest.TestCase):
    def test_truth_table_and_history_collision(self):
        histories = set()
        for a, b in product(range(2), repeat=2):
            result = nand(encode(a), encode(b))
            self.assertEqual(result.left, encode(1 - a * b))
            self.assertEqual(result.left, result.right)
            if result.left.read() == 1:
                histories.add(result.history)
        self.assertEqual(len(histories), 3)

    def test_restoration_at_noise_extremes(self):
        for a, b, k in product(range(2), range(2), (2, 4, 8, 64, 4096)):
            for x, y, l, m in product((0.9, 1.1), (0.9, 1.1), (-0.05, 0.05), (-0.05, 0.05)):
                p, q = encode(a, x, l), encode(b, y, m)
                result = nand(p, q, k)
                for out in (result.left, result.right):
                    self.assertLess(dist(rails(out), rails(encode(1 - a * b))), 1 / 160)
                    self.assertAlmostEqual(out.energy, 1)
                self.assertAlmostEqual(
                    fsum(v * v for v in result.history) + 2 / k, p.energy + q.energy
                )
                r, s = result.reverse()
                self.assertTrue(r.close_to(p) and s.close_to(q))

    def test_gate_domain(self):
        for pulse in [(0, 0), (float("inf"), 1), (float("nan"), 1)]:
            with self.assertRaises(ValueError):
                Pulse(*pulse)
        for k in (0, 1, 3.25):
            with self.assertRaises(ValueError):
                nand(encode(1), encode(1), k)
        with self.assertRaises(ValueError):
            nand(Pulse(0.25, 0.25), Pulse(0.25, 0.25), 8)  # E = 2/k
        with self.assertRaises(ValueError):
            nand(Pulse(-1, 0), Pulse(1, 0))  # sum vanishes
        with self.assertRaises(ValueError):
            Pulse(1, -1).read()


class NetworkTests(unittest.TestCase):
    def test_fork_all_rows(self):
        for bits in product(range(2), repeat=4):
            a, b, c, d = bits
            sources = dict(zip("abcd", [encode(bit) for bit in bits]))
            run = cascade(**sources)
            t = 1 - a * b
            self.assertEqual(run.read("left"), 1 - t * c)
            self.assertEqual(run.read("right"), 1 - t * d)
            self.assertEqual(len(run.terminals), 4)
            bill = run.audit(sources)
            self.assertAlmostEqual(bill.supplied, 2 + 2 / 8)
            self.assertAlmostEqual(bill.outputs, 4 / 8**2)
            self.assertAlmostEqual(bill.residual, 0)

    def test_both_noisy_ports_flow_without_a_read(self):
        a = b = encode(1, gain=0.9, leak=-0.05)
        c, d = encode(1), encode(0, leak=0.04)
        with patch.object(Pulse, "read", side_effect=AssertionError("premature read")):
            run = cascade(a, b, c, d)
            run.audit(dict(a=a, b=b, c=c, d=d))
        first = nand(a, b)
        for label, port, partner in [("left", first.left, c), ("right", first.right, d)]:
            actual = run.output(label)
            self.assertEqual(actual, nand(port, partner).left)
            self.assertNotEqual(actual, nand(encode(port.read()), partner).left)

    def test_reuse_and_mixed_clock_are_rejected(self):
        net = Circuit()
        x = net.launch("x", encode(1))
        y = net.launch("y", encode(0))
        z = net.launch("z", encode(1), level=1)
        with self.assertRaises(ValueError):
            net.nand("root", x, x)
        with self.assertRaises(ValueError):
            net.nand("root", x, z)
        p, q = net.nand("root", x, y)
        with self.assertRaises(ValueError):
            net.nand("child", p, x)
        net.nand("child", p, z)
        with self.assertRaises(ValueError):
            net.finish(left=q, right=q)
        self.assertAlmostEqual(net.finish().audit().residual, 0)

    def test_inconsistent_traces(self):
        run = cascade(*map(encode, [1, 0, 1, 1]))
        g = run.gates[0]
        dead = replace(g, history=(0, 0, 0, 0))
        corrupt = replace(run.terminals[1], pulse=encode(1))
        for bad in [
            replace(run, gates=(dead,) + run.gates[1:]),
            replace(run, terminals=run.terminals[1:]),
            replace(run, terminals=(run.terminals[0], corrupt) + run.terminals[2:]),
            replace(run, supplied=100),
        ]:
            with self.assertRaises(ValueError):
                bad.audit()

    def test_valid_same_output_substitution_needs_reference(self):
        expected = dict(zip("abcd", map(encode, [0, 1, 1, 0])))
        run = cascade(**expected)
        swap = nand(encode(1), encode(0)).history
        other = replace(run, gates=(replace(run.gates[0], history=swap),) + run.gates[1:])
        other.audit()  # Internally consistent with another input.
        with self.assertRaises(ValueError):
            other.audit(expected)

    def test_tree_compression_law(self):
        depth = 6
        for k in (2, 4, 8, 16, 64):
            net = Circuit(k)
            wires = [net.launch("start", encode(1))]
            for level in range(depth):
                children = []
                for i, wire in enumerate(wires):
                    tag = f"{level}-{i}"
                    partner = net.launch("p" + tag, encode(i % 2), level)
                    children.extend(net.nand("n" + tag, wire, partner))
                wires = children
            run = net.finish()
            bill = run.audit()
            self.assertEqual(len(run.gates), 2**depth - 1)
            self.assertAlmostEqual(bill.supplied, 1 + sum((2/k)**j for j in range(depth)))
            self.assertAlmostEqual(bill.outputs, (2/k)**depth)
            self.assertAlmostEqual(bill.residual, 0)


class ProgramTests(unittest.TestCase):
    def test_half_adder_and_xor(self):
        for x, y in product(range(2), repeat=2):
            a, b = encode(x), encode(y)
            for run, label, gates, supplied in (
                (xor(a, b), "xor", 4, 2.25),
                (half_adder(a, b), "sum", 6, 2.5),
            ):
                self.assertEqual(run.read(label), x ^ y)
                self.assertEqual(len(run.gates), gates)
                self.assertAlmostEqual(run.audit().supplied, supplied)
                self.assertAlmostEqual(run.audit().residual, 0)
                if label == "sum":
                    self.assertEqual(run.read("carry"), x & y)
                    self.assertAlmostEqual(run.audit().outputs, 2/8**2 + 4/8**3)

    def test_third_use_pays_for_recomputation(self):
        t = N("a", "b")
        run = compile_nand(
            {"x": t, "y": t, "z": t}, {"a": encode(1), "b": encode(1)}
        )
        self.assertEqual(len(run.gates), 2)
        self.assertEqual(len(run.terminals), 4)
        self.assertEqual(run.audit().supplied, 4.0)

    def test_aligned_adder_schedule(self):
        for n, k in product(range(2, 11), (2, 8, 64)):
            run = add_unsigned([encode(0)] * n, [encode(1)] * n, k)
            gates, sources, supplied, port = prediction(n, k)
            self.assertEqual((len(run.gates), len(run.sources)), (gates, sources))
            self.assertAlmostEqual(run.audit().supplied, float(supplied))
            expected = Counter({2*n - 1: 2, 2*n: 4})
            for r in range(n - 1):
                for j, v in enumerate((2, 6, 4)):
                    expected[2*r + j] += v * (r + 1)
            self.assertEqual(Counter(level for _, level in run.sources), expected)
            for t in run.terminals:
                if "." not in t.name:
                    self.assertEqual(t.level, 2*n + 2)
                    self.assertEqual(t.pulse.energy * k**(-t.level), float(port))

    def test_three_bit_adder_every_pair_noisy(self):
        def word(n):
            return [encode((n >> i) & 1, gain=0.9, leak=(-1)**i * 0.05) for i in range(3)]

        for x, y in product(range(8), repeat=2):
            run = add_unsigned(word(x), word(y))
            self.assertEqual(len(run.gates), 53)
            self.assertEqual(len(run.sources), 42)
            result = sum(run.read(f"s{i}") << i for i in range(3))
            self.assertEqual(result + 8 * run.read("carry"), x + y)
            levels = {t.level for t in run.terminals if t.name in ("carry", "s0", "s1", "s2")}
            self.assertEqual(len(levels), 1)
            self.assertAlmostEqual(run.audit().residual, 0)


if __name__ == "__main__":
    unittest.main()
