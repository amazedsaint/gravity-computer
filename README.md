# Gravity Computer

Can a wheel turn under a neighbour’s gravity, then pull two more wheels into position? **A powered simulation passes this test.** Gravity carries the bit, light measures the twist and electricity turns the wheel. The apparatus awaits a bench test. Whether gravitational waves alone can do all three jobs remains open.

[Read the paper](paper/GravityComputer.pdf) · [Work through one word](docs/Guide.md) · [Check the evidence](docs/Program.md) · [Browse the research](Research.md)

![A suspended eight-tip wheel, separate test masses and a mirror. The equations relate gravitational force, twist and spot shift.](paper/figures/balance.png)

*The proposed balance.* Only the wheel hangs from the fibre. The test masses sit on a separate fixture. The drawing enlarges the mirror and omits shielding, ballast and the return beam.

[Build the virtual bench](examples/bench/README.md) · [3D model](examples/bench/balance.glb) · [Editable Blender scene](examples/bench/balance.blend)

## What should move?

A mass M pulls on a wheel tip m with force GmM/r². Only the tangential part turns the wheel. Add the moments of all eight tips to get torque τ. At rest the fibre pushes back with κθ, where κ is the torsional stiffness. The mirror turns through θ, so the reflected beam turns through 2θ. At a detector 50 mm away, one microradian of twist moves the spot by 100 nm.

![Plan of the 300 g and 200 g reversal and the optical path through a beam splitter to a split detector.](paper/figures/readout.png)

The filled tips weigh 450 g and the open tips 50 g. Put 300 g in the upper seat of the plan and 200 g in the lower one. Swap them, let the wheel settle and subtract the second reading from the first. Halving the difference gives the response to one setting while cancelling a constant offset.

| Predicted half-difference | Clockwise positive |
|---|---:|
| Torque | −34.032 pN m |
| Angle | −3.403 µrad |
| Spot position | −340.3 nm |

The [single-wheel model](docs/Head.md#an-experiment-before-a-powered-gate) predicts **681 nm between spots**. Qualify the fibre and clamps before loading. Repeat blind swaps with equal masses and monitor tilt and charge. A signal during a sham swap would cast doubt on the interpretation.

## How a pull becomes a bit

Turn each neighbour to −22.5° for 0 or +22.5° for 1. A 0 supplies about +97.23 pN m and a 1 supplies the opposite. Give the receiver a fixed positive bias of one pull.

| Inputs | Net pulls | Bit written |
|---|---:|---:|
| 0, 0 | +3 | 1 |
| 0, 1 or 1, 0 | +1 | 1 |
| 1, 1 | −1 | 0 |

This is NAND. The detector controls a local drive that turns the receiver to a full ±22.5°. Its own masses can now signal both neighbours.

![A parent writes 1. Its children write 0 and 1, then their loads write 1 and 0.](paper/figures/handoff.png)

The children read the same parent with different companion bits. Each load pairs a child with a fixed 1, so it writes the opposite bit. Arrows show the intended readings. Gravity acts both ways.

Across 16 input words the [seven-wheel simulation](docs/Head.md) passes all 80 writes with balanced supports. Moving the full support weight to the positive side spoils 28. Removing gravity between stations spoils 36. The [force controls](docs/Controls.md) explain why even a correct truth table could have an electrical cause.

## Try it

From a checkout with Python 3.10 or newer, compare the central torque with the supports on one side and with the weights evenly split. Then try a reversible sum in the separate circuit model.

~~~sh
python3 -m pip install .
gravity-computer head
gravity-computer head --imbalance 0
gravity-computer add 5 3
~~~

[Interactive balance](examples/head.html) · [SDK examples](Research.md#run-the-research-sdk) · [Downloads](https://github.com/amazedsaint/gravity-computer/releases/latest) · [Reproduction guide](docs/Reproduction.md) · [Technical supplement](paper/Supplement.pdf)

Code and proofs use [MIT](LICENSE). The paper and illustrations use [CC BY 4.0](paper/LICENSE.md).
