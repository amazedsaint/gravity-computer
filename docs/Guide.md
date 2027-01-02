# Can the answer drive the next calculation?

A NAND gate returns zero for two ones and one for every other pair. Any Boolean circuit can be built from NAND gates. To use gravity as a circuit, the answer must arrive at two independently loaded receivers, and each receiver must be able to emit a signal of the same kind.

These simulations run offline in a browser. Start with the [support and pump experiment](../examples/reference.html). Choose input 0111 in A,B,U,V order. Read against the frame, then against a suspended reference. The [moving support](Yaw.md) can corrupt the parent and all four subsequent writes. In the wave panel, vary the input phase while holding its magnitude fixed. Both [wave outputs](Exchange.md) follow the phase error even when their magnitudes recover.

## Try to break the signal

In [Inside the signal band](../examples/stability.html), set the self shift to 1. Both outputs miss the shaded region. Enable the fixed offsets and sweep the input from 0.646 to 0.714. The two amplitudes finish in the region for every input in this range. The [energy argument](Detuning.md) explains why waiting cannot achieve that result without correction in this model.

For the mechanical experiment, lower the thermal allowance to 2% at 300 K. The bound becomes much weaker. The probability refers to an excursion beyond a chosen margin during the calculation. A margin excursion need not cause a wrong write. The [lab test](Thermal.md) checks whether the assumed noise spectrum is credible.

## First experiment — a moving carry

Download the [four-bit adder](../examples/carry.html). A wheel stores a bit by turning clockwise or counterclockwise. Its heavy tips attract the tips of nearby wheels. Each receiving wheel first turns slightly toward the masses around it. A local optical sensor and an electrical drive then turn that same wheel far enough for its neighbors to feel the new pattern.

~~~text
First digit      sites 0 ───────────── 8  9 10
                                       │  │  │
Second digit                  guard ───┘  │  └── receiver
                                carry ────┘
~~~

1. Choose **All wheels** with 15, 0 and an incoming 1. At tick 16, site 9 is one of the two carry copies. Advance one tick. The display moves along the line. Site 9 is still the same wheel, now pulling on site 10.
2. Choose **Finish**. Each group of eight retained labels reads `00110011`. Its first two labels are duplicate sum bits. The last carry, at site 33, is 1. Read the four zero sum bits with this high bit to get binary 10000, or 16.
3. Choose **Cut 9 ↔ 10 after tick 16**. The calculation completes the first digit normally and then deletes just that pair of forces. This example gives 18. The intervention is numerical. A real test would vary the hidden masses and their spacing.
4. Choose **Gravity off**. The sum appears correct again. Look at each pair of sum labels. They disagree. Change the operands and the displayed sum stays at 16.

The [512 time-dependent trials](../results/carry.csv) use all forces and powered feedback. The browser estimates the settled angle of each written wheel. The [solver comparison](Carry.md#what-was-tested) explains the difference. The demonstration needs external energy. The most important bench question is whether gravity carries the data when motion, electrical pickup and support forces are included. [Test a competing force](../examples/controls.html).

## Second experiment — a wave driving two receivers

### Follow a single answer

Choose inputs 1 and 0. Their NAND is 1. Send that answer to two gates. Give the left gate a second input of 1 and the right gate a second input of 0. The left gate should return 0. The right gate should return 1.

Now imagine doing this at three distinct frequencies at once. Each frequency has four independent input bits, giving 16 possibilities. The three sites together have 16 × 16 × 16 = 4,096 patterns. The [relay experiment](RelayTest.md) tries all of them. Both child gates receive the parent’s propagated complex field. The model specifies the routes, gains and reference fields. Only the final comparison uses the expected bit pattern.

### Set the path gain and phase

Download the [relay laboratory](../examples/relay_lab.html) and open it in a browser. The calculation runs locally.

1. Select **Unity gains**. Each branch carries a copy of the computed field. The dashed line is the signal a fresh gate expects.
2. Select **±4% stress**. One copy becomes stronger and the other weaker. The lab fails when any sampled error reaches 0.04 of a unit peak.
3. Choose **All occupied** and **Unity gains**. Rotate one arm by 60°. Equal incoming intensities can now give the wrong result because the relative phase changed.

## Why a change of pitch matters

Think of a tone at 600 Hz. The local interaction needs two inputs at 800 Hz and two at 500 Hz to produce 600 Hz again. These numbers illustrate ratios. No laboratory device at those frequencies is assumed.

The [converter lab](../examples/conversion_lab.html) starts with four separately aimed beams. The two pulses of the background wave bend the beams. A stationary observer then measures the right frequencies at one event. Try changing the burst from 16 cycles to 64. Even when its middle has the right pitch, the edges can drift out of step. Try a unit-amplitude target too. A stronger signal can still be a poor copy.

Can we replace the four sources with an output from the gate? A symmetry of this wave preserves one combination of frequency and direction. The gate output carries the wrong value for every input path. [See the experiment](Conversion.md) for the test, the result and the physical limits.

Tilting the axes can [match one frequency slot](Reversal.md). There is another constraint. In the [positive-action model](Action.md), focusing a wave can increase its local amplitude while leaving the total action unchanged. Two disjoint receivers cannot both receive a full copy of the incident difference under those assumptions. The test of an active pump is whether it supplies the missing gain while preserving the signal and respecting energy conservation.

## Four terms worth knowing

| Term | Meaning in this experiment |
|---|---|
| Carrier | The oscillation around which a message is encoded. The message is carried by the pattern of nearby frequencies. |
| Arm | A distinct incoming path. The local gravitational interaction uses four arms. |
| Polarization | The pattern in which a wave stretches transverse directions. The calculation follows its two independent components. |
| Restoration | Bringing the complete output wave back inside the next gate’s input tolerance, including its amplitude and phase. |

## Where the evidence ends

| Question | Finding | How to check it |
|---|---|---|
| Can a carry physically serve as the next input in a model? | Yes. The 35-wheel dynamics pass all 512 four-bit trials, including both possible incoming carries. | [Program and limits](Carry.md) and [control table](../results/carry.txt) |
| What is the smallest test of real gravity? | Measure a pair of shielded balances while changing hidden masses. Test the sign, distance dependence and unwanted coupling. | [Calibration](Balanced.md#what-to-measure-first) and [sham exchanges](Controls.md) |
| Is there a local interaction in the vacuum equations? | Yes. A fourth-order calculation preserves a particular polarization at a chosen crossing. | [Derivation](Resonance.md) and [interactive polarization test](../examples/polarization.html) |
| Can a circuit with specified transport work? | Yes. The sampled two-child experiment passes. A separate mathematical bound covers an ideal line of frequencies under stronger assumptions. | [Numerical tests](RelayTest.md) and [whole-line bound](Relay.md) |
| Can a fixed set of carriers circulate through those crossings unchanged? | No, for the selected geometry with a common clock and frequency-preserving paths. | [Frequency proof](Carrier.md) |
| Can a changing gravitational field deliver the required pitches? | Yes for four separately prepared probes. The same aligned geometry cannot route one generated ray directly into any input. | [Measurements](Conversion.md) and [proof](ConversionProof.md) |
| Has a finite gravitational system delivered two reusable results? | This remains open. A local calculation does not establish how the waves get to the receivers, where the energy comes from or how the input history escapes. | [Receiver measurements](PairVerdict.md) and [amplification constraints](Bridge.md) |

For the separate material-wave calculation, start with [the optical switch](ExactSwitch.md). For the physical and numerical assumptions, use the [research paper](../paper/GravityComputer.pdf), [source comparison](Sources.md) and [reproduction guide](Reproduction.md). Each proof states which equations or measurements it takes as inputs.
