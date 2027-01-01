# Build a reversible NAND tree

The [pumped gate](../gravity_computer/pumped.py) implements the real-amplitude reference model in [the auxiliary wave study](Pump.md#a-comparison-that-restores-both-outputs). It assumes a specific coupling, two initially empty output modes and a separate channel for the record. It can test routing, restoration and energy accounting. It cannot establish gravitational amplification or radiation of history.

Use Python 3.10 or newer from the repository root. A positive launch represents bit 0 and a negative launch represents bit 1. Each clean signal has magnitude one. The following three-gate fork uses a noisy 11 input, then sends one port to each child. The two partners encode 1 and 0.

```python
from gravity_computer.pumped import run_tree

start = -0.90
supplies = ((-1.10, 0.99), (-1.05, 1.01), (0.94, 1.00))
tree = run_tree(start, supplies)
bill = tree.audit(expected=(start, supplies))
print(tree.leaves)
print(bill.data, bill.auxiliary, bill.history, bill.outputs)
assert max(abs(v + 1) for v in tree.leaves) < 0.03747
assert abs(bill.residual) < 1e-12
```

Each pair supplies one new data amplitude and a fresh reference amplitude g. The gate takes the oldest available port, consumes it with the data amplitude and appends both child ports to the queue. The next gate receives the actual amplitude, without decoding or normalization. A tree with N gates retains N + 1 ports. Stop at any point to inspect spare ports in `tree.leaves`. A complete tree of depth d takes 2ᵈ − 1 pairs.

## What the audit checks

- `tree.records` holds the incoming amplitudes x and y, the reference g and the residual pump divided by √2, in gate order.
- `tree.recover()` walks the tree backwards from its free ports. At each gate it checks that inverse rotation reconstructs the original pump and two empty signal modes. It returns the initial amplitude and all supply pairs.
- `tree.audit()` checks the inverse and compares total incident energy with history plus free-port energy. Pass the original inputs as a tuple to check for a different valid history with identical outputs. Inputs are stored unchanged, so this comparison is exact.
- An auxiliary of amplitude √3 g splits into a reference g and pump √2 g. The model charges 3g² per gate. In a clean fork, four data units plus nine auxiliary units become nine history units and four output units. These are squared mode amplitudes. The model has no ADM or Bondi mass observable.

Use exact rational arithmetic for individual rotations or short trees.

```python
from fractions import Fraction as Q
from gravity_computer.pumped import rotate, undo

x, y, g = Q(-9, 10), Q(-11, 10), Q(99, 100)
left, right, rec = rotate(x, y, g)
assert undo(left, right, rec) == (x, y, g, g, 0, 0)
assert left**2 + right**2 + rec.energy == x**2 + y**2 + 3*g**2
```

For deep trees, use floats to avoid rapidly growing rational denominators. The inverse and energy checks use relative tolerance 10⁻¹¹ and absolute tolerance 10⁻¹³ for floats. The 6.4% restoration bound applies to real signals within 10% of their clean signed targets and g within 1% of one. Calls outside this range allow controls such as erasing a launch. The audit checks consistency even when restoration fails.

## Sharp error for the real gate

The maximum absolute output error on the published input box is **242912166161 / 6483400926161**, about **3.74668%** of one clean launch. The worst point in the archived rational grid attains the maximum on the entire continuous box.

Let Y be the desired sign, u = gx, v = gy and f = (u − 1)(v − 1)/2 − 1. Write t = Yf. Each control has magnitude between 0.891 and 1.111.

* If both controls are negative, Y = 1. The two factors in the product have magnitudes between 1.891 and 2.111. Thus L ≤ t ≤ U, where L = 1.891²/2 − 1 = 0.7879405 and U = 2.111²/2 − 1 = 1.2281605.
* Otherwise Y = −1. At least one factor has magnitude at most 0.111 and the other at most 2.111. Hence |t − 1| ≤ 0.111 × 2.111 / 2 = 0.1171605, again within [L, U].

For R(t) = 2t/(1 + t²), subtracting R(L) gives

    R(t) − R(L) = 2(t − L)(1 − tL) / ((1 + t²)(1 + L²)).

Both factors in the numerator are nonnegative because LU < 1. Also R(t) ≤ 1 by (1 − t)² ≥ 0. Each actual output o therefore satisfies 0.99 R(L) ≤ Yo = g R(t) ≤ 1.01. The larger error is 1 − 0.99 R(L), attained at x = y = −0.9 and g = 0.99. This strengthens the original 6.4% estimate for prescribed real amplitudes only. The same sharp upper bound applies gate by gate in any finite tree because it lies below the allowed 10% input error.

The [Lean checks](../formal/Coherence.lean) include `sharpBox` for the full rational input box after clearing denominators, and `attained` for its extreme value. The argument above applies to real amplitudes.

## Reproduce the published sample

```bash
python3 -m examples.pumped
python3 -m unittest tests.test_pumped -v
```

The [example](../examples/pumped.py) retains the original seed and [reported results](../results/pumped.txt). It audits every noisy tree before scoring it. The unit tests also cover a partial tree, erased launches, energy-preserving corruption and two different histories yielding identical ports.
