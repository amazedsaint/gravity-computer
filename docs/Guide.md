# Can a wave do the next calculation?

Imagine sending a pair of waves into a junction. Each carries a bit. A detector correctly reads the answer. Could we remove the detector and use the outgoing wave itself to operate two more junctions?

That is the test in this project. A **NAND gate** gives 0 for two ones and 1 for the other three input combinations. NAND gates can implement any Boolean circuit. The engineering challenge is to make the output good enough to use again.

## Follow a single answer

Choose inputs 1 and 0. Their NAND is 1. Send that answer to two gates. Give the left gate a second input of 1 and the right gate a second input of 0. The left gate should return 0. The right gate should return 1.

Now imagine doing this at three distinct frequencies at once. Each frequency has four independent input bits, giving 16 possibilities. The three sites together have 16 × 16 × 16 = 4,096 patterns. The [relay experiment](RelayTest.md) tries all of them. The child gates receive the parent’s complex field directly. Only the final comparison uses the expected bit pattern.

## Try it without installing anything

Download the [relay laboratory](../examples/relay_lab.html) and open it in a browser. The calculation runs locally.

1. Select **Unity gains**. Each branch carries a copy of the computed field. The dashed line is the signal a fresh gate expects.
2. Select **±4% stress**. One copy becomes stronger and the other weaker. The lab fails when any sampled error reaches 0.04 of a unit peak.
3. Choose **All occupied** and **Unity gains**. Rotate one arm by 60°. Equal incoming intensities can now give the wrong result because the relative phase changed.

## Why a change of pitch matters

Think of a tone at 600 Hz. The local interaction needs two inputs at 800 Hz and two at 500 Hz to produce 600 Hz again. These numbers illustrate ratios. No laboratory device at those frequencies is assumed.

The [converter lab](../examples/conversion_lab.html) starts with four separately aimed beams. The two pulses of the background wave bend the beams. A stationary observer then measures the right frequencies at one event. Try changing the burst from 16 cycles to 64. Even when its middle has the right pitch, the edges can drift out of step. Try a unit-amplitude target too. A stronger signal can still be a poor copy.

Can we replace the four sources with an output from the gate? A symmetry of this wave preserves one combination of frequency and direction. The gate output carries the wrong value for every input path. [See the experiment](Conversion.md) for the test, the result and the physical limits.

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
| Is there a local interaction in the vacuum equations? | Yes. A fourth-order calculation preserves a particular polarization at a chosen crossing. | [Derivation](Resonance.md) and [interactive polarization test](../examples/polarization.html) |
| Can a circuit with specified transport work? | Yes. The sampled two-child experiment passes. A separate mathematical bound covers an ideal line of frequencies under stronger assumptions. | [Numerical tests](RelayTest.md) and [whole-line bound](Relay.md) |
| Can a fixed set of carriers circulate through those crossings unchanged? | No, for the selected geometry with a common clock and frequency-preserving paths. | [Frequency proof](Carrier.md) |
| Can a changing gravitational field deliver the required pitches? | Yes for four separately prepared probes. The same aligned geometry cannot route one generated ray directly into any input. | [Measurements](Conversion.md) and [proof](ConversionProof.md) |
| Has a finite gravitational system delivered two reusable results? | This remains open. A local calculation does not establish how the waves get to the receivers, where the energy comes from or how the input history escapes. | [Receiver measurements](PairVerdict.md) and [amplification constraints](Bridge.md) |

For the separate material-wave calculation, start with [the optical switch](ExactSwitch.md). For the physical and numerical assumptions, use the [research paper](../paper/GravityComputer.pdf), [source comparison](Sources.md) and [reproduction guide](Reproduction.md). Each proof states which equations or measurements it takes as inputs.
