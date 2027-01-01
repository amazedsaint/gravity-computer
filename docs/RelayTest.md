# A four-arm spectral relay with two live children

**Experiment goal.** Take one three-site input pattern through a parent NAND and feed its actual output spectra to two independently driven NANDs. At every receiving arm compare each complex field with a freshly prepared template at the designated scale. Require maximum absolute error below 0.04 in the sampled windows for every input. Record whether the underlying geometry can supply the required frequency, gain and polarization. A successful physical experiment additionally needs a common regular vacuum development with finite incoming energy, causally reachable receivers, and the input record measured in other radiation.

**Result.** The normalized spectral network passes the numerical test. With disturbances in both helicities, the worst primary error is 0.000750282, or 0.0751% rounded up, in unit-peak coordinates. We cannot certify a physical gate. In the selected geometry elastic paths on one clock cannot supply a closed set of carriers.

[Whole-line bound](Relay.md) · [Einstein calculation](Resonance.md) · [Four terminal slots](Arms.md) · [Frequency restrictions](Carrier.md) · [Gain and timing](Bridge.md) · [Source statements](Sources.md)

## Try a fork

Download [the offline relay lab](../examples/relay_lab.html) and open the file in a browser. Set the twelve bits, then compare unity gains, the 4% stress test, and a phase change on one arm. The lab recomputes the aligned scalar model locally. It shares the quadrature matrices with the CPU script. Verify these by running `python3 tools/relay_lab.py` or regenerate them with `--write`.

## What enters each gate?

Give each of three adjacent sites its own four bits a,b,c,d. Supply two surrounding guard sites. Let r be one on the three data sites and zero on the guards. Prepare each input as a sum of translated normal-mask profiles. The reference is a fresh track with pattern r at each NAND. The same seven-interaction circuit is used three times.

    Parent field = gate(a,b,reference)
    Left field   = gate(route₊(Parent field),c,reference)
    Right field  = gate(route₋(Parent field),d,reference)

The symbols a through d on the right stand for prepared fields. A gate produces two outgoing quartets. The prescribed scalar factors on the two destinations are 1+g and 1−g. The children use both parent branches directly. The expected patterns for scoring are p = r−ab, r−pc and r−pd. The scorer never re-encodes an internal wire. All 16³ = 4,096 ordered inputs are evaluated.

**Model boundary.** The quartic dependence and the two-component coefficient table follow from the local mixed plane-wave calculation. Frequency conversion, routing, compensation for the local coefficient and its propagation factor, independent supply tracks, and all linear path gains are prescribed. The kernel is the normalized principal lens integral evaluated numerically. Each output branch copies a sum of paths. No energy for these paths is inferred from the algebra. Higher perturbative orders, off-channel radiation, backreaction, the lift cutoff and the realization of the lens geometry are absent.

## How the fields are resolved

In the dimensionless x coordinate use D = 16, m = 4, N = 8, spacing L = 128 and cosine power 2p with p = 1,048,576. These are tractable test parameters outside the [analytic sufficient range](Relay.md). Direct evaluation of the trigonometric polynomial avoids allocating 2,097,153 delay coefficients. A literal expansion would request 33,554,468 scalar path summands per NAND, before converting any of them into physical bridges. The [cost API](../gravity_computer/bridge.py) counts these without enumerating them.

For each value of w, integrate the rotated radial expression in [the kernel derivation](Relay.md) up to t = 48^(2/D) by 160-point Gauss–Legendre quadrature. Compute the cosine transform from 0 to 2 with 1,024 trapezoidal panels. This gives K(0) ≈ 0.250394983565 + 0.043447651184 i. Divide by the complex value at zero. In each of five cells use 33 nodes with scaled coordinate π√p (x−kL)/L from −8 to 8. Normalize the sampled cosine weights within each cell. Use a dense matrix of kernel differences with no periodic wraparound.

The scalar [CPU run](../experiments/relay/fork.py) tests the node values and, for the designated case, a separate 64-point uniform observation grid per cell between peaks. The [two-component run](../experiments/relay/two_modes.py) scores all 320 observation points per field, including the centers, after routing. The finite window omits the rest of the line. Numerical refinement is a sensitivity check. Only the [separate analytic argument](Relay.md) treats the entire line.

## Results

| Spacing | p | g | Passing patterns | Worst sampled error |
|---:|---:|---:|---:|---:|
| 64 | 65,536 | 0.0005 | 4,096 | 0.016490081 |
| 96 | 65,536 | 0.0005 | 4,096 | 0.013184081 |
| 128 | 65,536 | 0.0005 | 4,096 | 0.026863505 |
| 128 | 1,048,576 | 0 | 4,096 | 0.000250294 |
| 128 | 1,048,576 | 0.0005 | 4,096 | 0.000748951 |
| 128 | 1,048,576 | 0.01 | 4,096 | 0.010246053 |
| 128 | 1,048,576 | 0.04 | 0 | 0.040238652 |

At fixed p increasing spacing also broadens the selected neighborhoods. Wider spacing by itself need not improve the comparison. At the designated point doubling Fourier panels, radial order or within-cell sampling and expanding the cell window separately changed each recorded maximum by less than 10⁻¹². This is no estimate of the truncation error beyond the five cells. [CPU data](../results/relay.txt) · [GPU data](../results/relay_gpu.txt)

A second implementation on a GPU evaluates the aligned polynomial by fourth powers and performs the convolution by direct summation. The CPU uses the signed four-arm products. The comparison covers 4,096 patterns × 3 emissions after convolution × 165 samples, before the final two destination gains. The maximum absolute difference was 4.44 × 10⁻¹⁶. Both programs share the input fields and kernel matrix.

### Carry both helicities

The [two-component calculation](../results/two_modes.txt) first checks all 16 basis columns against the [Einstein residual](../results/resonance.txt). It propagates both components, including through the difference of two nearly equal terms, with no projection onto the ideal polarization. Before the gate add distinct deterministic complex disturbances of modulus η to every externally supplied component. On each destination multiply the two helicities by opposite phases ±jη for arm j = 1,…,4, reversing the signs for the second branch. Both branches retain g = 0.0005.

| Incident η | Passing patterns | Worst primary error | Worst secondary error | Largest departure from the elliptic line before routing |
|---:|---:|---:|---:|---:|
| 0 | 4,096 | 0.000748952 | 0.000003046 | 3.47 × 10⁻¹⁸ |
| 0.000001 | 4,096 | 0.000750282 | 0.000003050 | 8.05 × 10⁻¹¹ |

Errors in this table are rounded up. The last column scores |secondary−ξ·primary| before the next arm's phase change. It is an absolute error even when the main component vanishes. This finite disturbance pattern does not exhaust the independent error disks.

### Controls

* With both data tracks occupied, apply a phase of π/3 to just one of the four arms carrying the first input. The wrong output has magnitude 0.99976. Applying that phase to all four copies cancels it.
* Removing the first group on 11 or the occupied reference on 00 causes an order-one error. Without a reference a zero-preserving interaction cannot emit a one from silence.
* With a fresh occupied second operand and alternating branch gains, 256 consecutive directly fed inversions have worst sampled error 0.000256787. This check follows one route through the network.
* At 4% opposite gain errors the scalar fork violates its strict 4% admission criterion on every input.

## Reproduce

Install NumPy for this SDK module. From the repository root run

~~~bash
export OPENBLAS_NUM_THREADS=1
python3 experiments/resonance/quartic.py
python3 experiments/resonance/check_riemann.py
python3 -m examples.bridge
python3 experiments/relay/vector_bound.py
python3 experiments/relay/fork.py --refine
python3 experiments/relay/two_modes.py
~~~

For the optional second implementation, compile with CUDA on a compatible device.

~~~bash
tmpdir=$(mktemp -d)
nvcc -O3 -arch=native experiments/relay/fork.cu -o "$tmpdir/fork"
python3 experiments/relay/fork.py --gpu "$tmpdir/fork" --refine
~~~

A minimal live fork uses the [SDK](../gravity_computer/relay.py).

~~~python
import numpy as np
from gravity_computer.arms import broadcast
from gravity_computer.relay import Relay

g = Relay(5)
def emit(bits):
    return broadcast(g.field([0,*bits,0]))

r = emit([1,1,1])
a, b = emit([1,0,1]), emit([0,1,1])
left, right = g.fork(a,b,r,gains=(1.0005,.9995))
l = g.fork(left,emit([0,1,1]),r)
h = g.fork(right,emit([1,0,1]),r)
assert np.max(abs(l[0][0]-emit([1,0,1])[0])) < .002
assert np.max(abs(h[0][0]-emit([0,1,1])[0])) < .002
~~~

## The next physical test

Before a full fork, deliver one normalized emission to a second crossing. Use the same physical clock for launch and reception, or derive the frequency conversion explicitly. Measure the four complex tensor transfers, including their relative delay and both screen polarizations, without fitting coefficients to the input word. Require the resulting fields to pass the second interaction without resynthesis. At fixed incoming energy, compare with the result obtained by suppressing the mixed source. Check the constraint residuals, independent path arrival times, horizon diagnostics and the outgoing record. This is the remaining transport problem.
