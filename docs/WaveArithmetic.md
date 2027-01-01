# A four-bit computer with signal-level checks at every NAND

**The three-stage four-bit adder passed every wire on all 256 input pairs in a finite-pulse simulation with mild propagation disturbances.** Its largest relative complex waveform error was 4.36%. A stronger disturbance setting passed all two-child trials yet failed even one-bit addition. These model results establish neither a fabrication tolerance nor a device speed.

An [independent propagation calculation](AdderCheck.md) checks the full wiring under mild disturbances. An integer interval lower sum proves eight failures in the ideal order-64 model.

[Gate and error box](Parametric.md) · [Pulse model](Pulses.md) · [Adder source](../gravity_computer/parametric.py) · [Arithmetic experiment](../experiments/parametric/arithmetic.py) · [Internal wire analysis](Edges.md)

## Routing a signal once

In the signed convention bit 0 is +1 and bit 1 is −1. A NAND of x and a fresh logical one is an inverter. To duplicate a waveform use two such gates in series. Both outputs of the second gate carry the original logical sign. The first gate's spare port goes to a separate sink. All logical ones, references and harmonic supplies must be provided independently.

For bits x and y, use the following routing for XOR and an inverted carry.

1. Duplicate each input. This costs four gates.
2. Use one copy of each for a NAND. Reserve one of its two outputs as the inverted carry. Duplicate the other. This step takes three gates.
3. Combine the two remaining operands with these last copies in separate NANDs. NAND the two results to obtain XOR. This takes three more gates.

Two such blocks compute the sum of two data bits and carry-in. One final NAND on their inverted carries produces the next carry by De Morgan's law. There are 21 gates and 12 fresh logical ones per bit. The four-bit network has 84 gates, 48 fresh ones, an initial logical zero, eight data fields, 84 unit references and independent harmonic supplies. For the three-stage design this entails 252 nonlinear sections, 84 initially empty harmonic inputs and 168 nonzero harmonic supplies. Routing assumes lossless delays that bring the two inputs, reference and pumps to each interaction at a common time. No routing, clock or pump-distribution cost is hidden in an efficiency estimate here.

The [SDK](../gravity_computer/parametric.py) gives the same circuit a scalar or a pulse backend. The waveform simulator advances an independent copy of the envelope at each child. Identical incident arrays at the same operation are evaluated once for speed. No interpolation, thresholding, retiming, peak normalization or truth-dependent signal replacement occurs inside the adder. An independent Boolean calculation supplies the targets after propagation.

## Nominal scalar arithmetic

Each design passed all 256 additions on ideal inputs and a second set of 256 additions with independent signed 0.1 perturbations to the eight real inputs. The [record](../results/wave_audit.txt) reports the final fields. Deep restoration can round the last output to machine precision. The [interval proof](Parametric.md) gives the appropriate worst-case guarantee for independent componentwise errors.

~~~python
from gravity_computer.parametric import THREE, add

# A low-bit-first 5 and 3.
result = add([-1., 1., -1., 1.], [-1., -1., 1., 1.], stages=THREE)
assert result.gates == 84 and result.consumed_ones == 48
assert [v.real < 0 for v in result.fields] == [0, 0, 0, 1, 0]
~~~

## Finite pulses

Use T(t) = exp(−|t|ᵐ). The field error is the complex L² distance to the appropriate signed template divided by the template norm. A pair passes if every tested wire has error ≤ 0.064. The two splitter outputs of a single gate are identical in this model. The table uses the three-stage design. A final pass checks the four sum bits and final carry only.

| Propagation | Order | Pairs passing every wire | Pairs passing final fields | Worst wire | Worst final |
|---|---:|---:|---:|---:|---:|
| Ideal | 64 | 248/256 | 256/256 | 0.06536 | 0.05243 |
| Ideal | 96 | 256/256 | 256/256 | 0.05318 | 0.04267 |
| Mild | 64 | 256/256 | 256/256 | 0.04361 | 0.03881 |
| Mild | 96 | 256/256 | 256/256 | 0.04358 | 0.04358 |

The ideal rows use the [independent edge quadrature](Edges.md). The mild rows use 2,048 time samples on [−2,2) and 48 propagation steps per section. The mild values of (delay, dispersion, loss, mismatch) are (0.005, 0.0001, 0.02, 0.03) in [the normalized equations](Pulses.md). With 1,024 samples and 24 steps the two worst wire errors change by less than 0.000002. A fully uncached simulation at order 64 and this lower resolution reproduced the maximum 0.04361013446.

At the stronger combination (0.01, 0.0002, 0.05, 0.05), the three-stage device passed all 16 two-child trials. Yet every one-bit and two-bit input pair failed the adder criterion. At one bit the largest final error was 0.06606 under refinement. Signs were correct. A passing fork establishes operation over a particular depth and input set only.

## Does dispersion help?

We isolated the eight failing order-64 additions diagnosed by [gate 78](Edges.md). For each term of the mild setting, keep just that term or remove just that term from the full combination. The numbers are the largest relative error at this gate with 4,096 samples and 64 steps per section.

| Term | Only this term | All except this term |
|---|---:|---:|
| Relative group delay | 0.06953 | 0.04066 |
| Dispersion | **0.03096** | **0.07721** |
| Loss | 0.07224 | 0.03590 |
| Phase mismatch | 0.06649 | 0.04194 |

All four terms together give 0.04330. Without any propagation terms the uniform-grid estimate is 0.06536. In this particular model the dispersion term changes the complex shape near edges where the local transfer fails. Removing dispersion is the only one of these four removals that causes a failure. Doubling the time grid and propagation steps changed the tabulated gate-78 errors by at most 0.000213. This finding is specific to this pulse, coefficient convention, length and circuit. It gives no license to increase dispersion without bound.

## Reproduce

~~~bash
export OPENBLAS_NUM_THREADS=1
python3 -m examples.parametric
python3 tools/wave_audit.py
python3 experiments/parametric/arithmetic.py
python3 experiments/parametric/edges.py
python3 experiments/parametric/arithmetic.py --full
python3 experiments/parametric/probe.py
~~~

The last two runs are longer and are separate from the default CPU suite. Compare the [small circuits](../results/arithmetic.txt), [full four-bit runs](../results/adder_full.txt), [independent integration](../results/edges.txt) and [gate-78 controls](../results/edge_probe.txt). All signal units and disturbance strengths are dimensionless. Physical delays, references, phase locking, parasitic channels and finite detector bandwidth require a laboratory test.
