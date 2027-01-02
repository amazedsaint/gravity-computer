# Experiments and executable examples

[Build the torsion balance in a 3D simulator](bench/README.md). Swap two stationary test masses and watch a laser spot move. The build specification includes SI dimensions, an editable Blender scene generator and a reference solver with gravity-off and sham controls.

Open a downloaded HTML file in a browser. The simulations run locally. Start with the [five-write example](../docs/Guide.md). The wheel that reads the parent signal becomes the source for the child. Change only one child input, then inspect the other child and both loads.

For the wave experiments, start by assuming that the paths supply exactly what a receiver expects. Then remove one assumption at a time. Can the carrier reach the right arm? Does the energy reach both outputs at once? Does an error in phase vanish? These are separate requirements for repeated use.

| Start here | What to vary | What to watch |
|---|---|---|
| [Support and pumps](reference.html) | Move the reference, remove gravity or change the pump settings | Compare five loaded writes and the two wave amplitudes and phases. |
| [Force controls](controls.html) | Reverse the source and exchange dense inserts | A charge pattern can imitate a gravitational signal. |
| [Half-adder](balanced.html) | Remove mass contrast or shorten settling | Compare the two copies of sum and carry. |
| [Four-bit carry](carry.html) | Cut the link after digit one or switch gravity off | The final sum can pass while the two copies disagree. |
| [Spectral relay](relay_lab.html) | Change the prescribed gain and phase | Both children use the propagated parent spectrum. |
| [Converter](conversion_lab.html) and [axis geometry](axis_lab.html) | Lengthen the pulse or tilt the background | A correct central frequency leaves phase and routing requirements. |
| [Inside the signal band](stability.html) | Change temperature, seed and frequency offsets | Watch both wave trajectories and the thermal crossing bound for one word. |
| [What reaches the receiver?](handoff.html) | Change two detector gains or rotate the child frames | A current can change sign and an angle appears twice in the wave phase. |
| [What can a receiver keep?](window.html) | Exchange optical paths or change the flight length and clock | Compare detector errors with beam errors. Watch a frequency-matched packet miss the receiver. |
| [What survives a handoff?](shape.html) | Choose a branch and depth or change detector illumination | A wider packet can lose more signal. Detector imbalance can imitate a twist. |
| [What changes under load?](budget.html) | Disconnect both children or vary the ripple phase | A powered receiver can feed its input. A delayed reading can reverse a twist. |
| [How much of the message survives?](diffraction.html) | Change the number of wave interactions and shift the shutter | Even the combined signal fades. Two light bursts can reverse the readout. |
| [Can both receivers use the signal?](crossings.html) | Divide the pump budget and vary mirror alignment | The weakest channel limits reuse. The latch needs a quiet measurement window. |
| [Two additions on one rail](line.html) | Size the support, compare false positives and narrow the probe spectrum | A correct display can hide failed writes. A bright patch can hide tiny energy transfer. |
| [What reaches the neighbor?](mounts.html) | Sweep a mount resonance and displace a wave pump | Verify a differential twist against a mechanical control and compare two illuminated fields |
| [How much room for error?](leveling.html) | Tilt a wheel, balance its tips and narrow a frequency band | Compare the sensing reserve with sampled settings and the filter slope with its total variation |
| [What moves the reading?](suspension.html) | Sweep the two modes of a hanging rotor and combine four early wave readings | Compare support motion with a detector allowance and test the sensitivity of a timed exposure |
| [Can the detector tell?](receiver.html) | Translate a mirror and choose the incidence angle. Resize a planar disk | Compare optical error with a neighboring pull and measure the cost of collecting a timing pulse |
| [What reaches the receiver?](head.html) | Split a support weight and change the diameter of a wave array | Compare the torque with one bit and the field error with the recovered timing error |
| [Pulse readout](impulse.html) and [electronic feedback](settling.html) | Change the timing or damping | The receiver needs time to settle and clear. |

[Model assumptions](../docs/Guide.md) · [Research index](../Research.md) · [Trajectory and proof reproduction](../docs/Reproduction.md)

## From two real amplitudes to a binary adder

Run from the repository root with Python 3.10 or later. These programs use the standard library. They model a **specified** interaction between modes. Whether gravity can implement it is open.

| Command | What to look for |
| --- | --- |
| `python3 -m examples.parametric` | [Coherent wave addition](../docs/WaveArithmetic.md) with two or three depleted-pump sections and no intermediate decoding |
| `python3 -m examples.pumped` | [Reversible real amplitudes](../docs/PumpedSDK.md), including noisy trees and energy audits |
| `python3 -m examples.coherent` | [Complex return](../docs/Coherent.md) under path errors, with a sharp failure case |
| `python3 -m examples.screen` | [Two-port test](../docs/Diagnostics.md) against measured tensor samples |
| `python3 -m examples.cascade` | All 16 ways to feed a gate and its two children, with signed input errors |
| `python3 -m examples.xor` | The actual amplitudes left on the rails after four NANDs |
| `python3 -m examples.half_adder` | Sum and carry aligned at level 3 |
| `python3 -m examples.add 5 3` | Three-bit addition with a four-bit result, `101 + 011 = 1000` |
| `python3 -m examples.scaling` | How fast a single answer pulse fades as the word gets wider |
| `python3 -m unittest discover -s tests -v` | Truth tables, reverse checks, energy accounting and failure cases |

## Follow one wave

A pulse uses two real amplitudes. Zero is (1, 0) and one is (0, 1). Give the first operand a small negative leak. Its sign is still in the history after the two useful outputs leave.

```python
from gravity_computer import encode, nand

a, b = encode(1, gain=0.93, leak=-0.02), encode(1)
gate = nand(a, b)
print(gate.left, gate.right)
print(gate.reverse())  # recovers both signed input pulses

left = nand(gate.left, encode(1))
right = nand(gate.right, encode(0))
print(left.left.read(), right.left.read())  # 1 1
```

The outputs have identical local amplitudes. Each lasts 1/k as long as its inputs. A unit pulse at level j costs k<sup>−j</sup> in the initial units. A gate diverts exactly 2/k energy units, measured at its own level, into its two outgoing ports. The remaining energy stays in four history modes.

For an audited run, use `Circuit`. Each wire can be consumed once, and the two inputs must have the same clock level.

```python
from gravity_computer import Circuit, encode

net = Circuit(k=8)
a = net.launch("a", encode(1))
b = net.launch("b", encode(0))
p, q = net.nand("first", a, b)
carry, spare = net.nand("second", p, q)
run = net.finish(carry=carry)
print(run.read("carry"))  # AND(1, 0) = 0
print(run.audit())        # includes the spare port
print(run.recover())      # walks backwards from the terminal ports
```

`recover()` uses wiring and histories. The trace stores no copy of the initial amplitudes. `audit()` verifies both outputs and the energy balance up to floating-point tolerance. Different inputs can produce exactly the same useful outputs and energy. To distinguish another consistent run, pass a trusted reference to `run.audit({"a": encode(1), "b": encode(0)})`.

## Why pay for extra inputs?

Let q(x) = x<sub>1</sub><sup>2</sup>/‖x‖<sup>2</sup> be the fraction of pulse energy in rail one. NAND sends q(a)q(b) = t to

<p align="center"><img src="../docs/equations/03a5b5d389176cc72aa9.png" alt="f(t)=((1−t)^(2))/((1−t)^(2)+t^(2)),  /  f^(′)(t)=(−2t(1−t))/(((1−t)^(2)+t^(2))^(2))≤0." width="271"></p>

If every variable enters at level zero in the same encoding, each NAND reverses the direction of monotonicity. With only equal-level gates and ordinary wires, every even level is nondecreasing in all input fractions and every odd level is nonincreasing. Final intensity comparison preserves this ordering away from ties. XOR increases with the first bit when the second is zero and decreases when it is one. This restricted network cannot produce XOR.

Our solution supplies extra copies of external operands at later levels. For N(a, b) = NAND(a, b), take t = N(a, b), then p = N(a, t) and q = N(b, t). The two uses of t consume its two ports. The later uses of a, b cost another 2/k for ideal inputs. Finally N(p, q) is XOR. A half adder also needs N(t, t) at the same final clock. Recomputing t one level later adds 2/k to the bill. At k = 8 the six gates consume 2.5 supplied units. Histories take 2.4609375 and all free ports take 0.0390625.

```python
from gravity_computer import N, compile_nand, encode

t = N("a", "b")
s = N(N("a", t), N("b", t))
run = compile_nand({"sum": s, "carry": N(t, t)}, {"a": encode(1), "b": encode(1)})
print(run.read("sum"), run.read("carry"))  # 0 1
print(run.sources)  # each paid launch and its clock level
```

Reuse the same `N` object to share an available port at the same level. A third use triggers recomputation. Each string leaf always requests a paid pulse. The compiler assumes external preparation at the specified times. Costs of clock control and routing lie outside this model.

## Why the energy curve flattens

The unsigned adder uses a ripple carry. Write t<sub>i</sub> = N(a<sub>i</sub>, b<sub>i</sub>) and p<sub>i</sub> = a<sub>i</sub> ⊕ b<sub>i</sub> using the four-gate formula above. The low bit gives s<sub>0</sub> = p<sub>0</sub> and c<sub>0</sub> = N(t<sub>0</sub>, t<sub>0</sub>). For i ≥ 1 use

<p align="center"><img src="../docs/equations/0cf46b91c9fd613db73d.png" alt="u_(i)=N(p_(i),c_(i−1)),  /  s_(i)=p_(i)⊕c_(i−1),  /  c_(i)=N(t_(i),u_(i))." width="167"></p>

For width n ≥ 2, all named answers finish at level D = 2n + 2. The first full addition has carry depth 5 and sum depth 6. Each further bit adds two to the deepest path. The following counts describe this compiler, with no optimality claim.

| Part | Instances | NANDs per instance | Paid launches per instance |
| --- | ---: | ---: | ---: |
| Sum XOR, including p<sub>0</sub> | n | 4 | 4 for p<sub>0</sub>, otherwise 0 |
| Other partial XORs p<sub>i</sub> | n(n − 1) | 4 | 4 |
| Low carry c<sub>0</sub> | 2(n − 1) | 2 | 2 |
| Other carries c<sub>i</sub> | 1 + (n − 1)(n − 2) | 3 | 2 |

To see the counts, each sum s<sub>i</sub> for i ≥ 1 requests p<sub>i</sub> and c<sub>i−1</sub> at both D − 2 and D − 3. A carry c<sub>i</sub> for i ≥ 1 at level d requests the same pair at d − 2. Starting with c<sub>n−1</sub> at D and walking down the bit indices gives exactly these distinct levels, with both ports serving coincident requests.

* For 0 ≤ i &#60; n − 1, the carry c<sub>i</sub> ends once at each level from 2i + 3 through D − 2.
* For 1 ≤ i &#60; n, the partial p<sub>i</sub> ends once at each level from 2i + 1 through D − 2.

Each XOR needs two ports of its internal NAND. A coincident third request for that NAND therefore costs an additional gate. Summing the table gives 7n<sup>2</sup> − 5n + 5 NAND gates and 6n<sup>2</sup> − 6n + 6 paid pulses.

An external-input XOR ending at d needs two launches at d − 2 and two at d − 3. Each carry ending at d needs two at d − 2 for t<sub>i</sub>. Collect these terms by launch level. With z = 1/k the ideal input energy is

<p align="center"><img src="../docs/equations/71c9bdf00319e01fd27e.png" alt="E_(n)=2(1+2z)[z^(2n−1)+(1+z)∑_(r=0)^(n−2)(r+1)z^(2r)]  /  ⟶(2(1+2z))/((1−z)(1−z^(2)))." width="420"></p>

At k = 8, the limit is about 2.90249433. A 32-bit run uses 7,013 gates and 5,958 external pulses. **One named answer port has energy 8<sup>−66</sup> ≈ 2.49 × 10<sup>−60</sup>** in the initial units. Reading normalized coefficients in software assumes access to that increasingly weak signal. The bounded input sum provides no fixed-noise guarantee for an external reader.
