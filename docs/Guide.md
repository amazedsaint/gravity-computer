# Follow one word through seven wheels

A detector that sees the right sign once may still leave the wheel too far from its commanded angle to move a neighbour. To test reuse, follow the same five writes all the way to the two loads.

![The two children read the central wheel, then feed separate loads.](../paper/figures/handoff.png)

## Read the row from the middle out

Each wheel holds a 0 at −22.5° or a 1 at +22.5°. A receiver first turns toward neutral. Its two neighbours pull while it senses. A biased [optical readout](Readout.md) controls a local drive that writes 0 only when both neighbours hold 1.

Start with A = 0, B = 1, U = 1 and V = 0. The fixed outer wheels stay at 1. Bold entries are freshly written.

| Stage | Fixed | U site | A site | Centre | B site | V site | Fixed |
|---|---:|---:|---:|---:|---:|---:|---:|
| Prepare | 1 | 1 | 0 | 1 | 1 | 0 | 1 |
| Parent | 1 | 1 | 0 | **1** | 1 | 0 | 1 |
| Children | 1 | 1 | **0** | 1 | **1** | 0 | 1 |
| Loads | 1 | **1** | 0 | 1 | 1 | **0** | 1 |

Both children read the parent’s 1. The left child also sees U = 1, so it writes 0. The right sees V = 0 and writes 1. Their loads invert those answers. For this word several writes reproduce the initial bit. That makes checking a final snapshot especially misleading.

## Check the motion

Find **word 0110** in the [record](../results/head.txt). The digits are A, B, U, V in that order. The first five readings are signed latch voltages in units of 51.7 mV. Each must reach 10. The next five are angles in radians, in write order.

| Parent | Left child | Right child | Left load | Right load |
|---:|---:|---:|---:|---:|
| +0.392677 | −0.392672 | +0.392677 | +0.392678 | −0.392672 |

Every value lies within 0.001 rad of its target. It takes about 3.62 hours of simulated time to prepare, write and clear the row.

## Try to fool the receiver

* [Move the weights](../examples/head.html). At station 3 a one-sided bracket bias exceeds a neighbouring pull. Balance the weights and the neutral tip torque vanishes.
* [Inject 1% mismatch](../examples/handoff.html) in the separate two-mirror detector. The target becomes −4.358 even though the wheel mirror still leads. Swap which detector sees which mirror.
* [Disable gravity](../examples/carry.html) in the four-bit adder and try 15 + 0 + 1. A fixed answer of 16 looks convincing until you change the inputs.

The [bench protocol](Head.md#an-experiment-before-a-powered-gate) tests a single pull. The [evidence ledger](Program.md) explains what would establish a physical cascade.
