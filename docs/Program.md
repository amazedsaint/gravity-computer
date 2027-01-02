# What would establish a reusable gravitational gate?

A parent has to move two independently loaded children. Each child must emit a signal usable by another receiver. A detector reading alone establishes neither step.

## The experimental decision

The immediate test is the [single-wheel reversal](Head.md#an-experiment-before-a-powered-gate). The table gives predictions and rejection tests. No bench results are claimed.

| Test | Prediction | What would undermine it? |
|---|---|---|
| Calibrate the [optical lever](Moving.md) | At a 50 mm optical distance, 1 µrad moves the spot 100 nm | A translation at fixed angle produces a comparable spot shift |
| Reverse the [local masses](Head.md) | Exchanging 300 g and 200 g gives −34.032 pN m half-difference | A sham exchange reproduces the signal, or torque follows charge or tilt |
| Isolate the [gravitational link](Balanced.md#what-to-measure-first) | The component odd in the two mass contrasts and source angle falls from 72.07 to 12.04 pN m in magnitude from 25 to 30 cm | Correlated error exceeds 0.721 pN m for a 1% test at 25 cm |
| Load the [two children](Guide.md) | Each of 16 input words yields five angles within 0.001 rad of target and signed latches of at least 10 | The voltage margin disappears, a child cannot move its load or support motion carries the bit |

Qualify the fibre and clamps before loading. The proposed 147 µm fibre carries 1.437 GPa nominal stress. Measure guide reactions, beam clearance and the gravity of the completed arms and wiring. Repeat the [force controls](Controls.md) during powered operation.

## Which results can be combined?

| Evidence | Established within the model | Remaining dependency |
|---|---|---|
| [Direct torque bound](Head.md) | Below 3.30 pN m from specified added parts under the stated pose and machining limits | Show that the moving instrument stays inside those limits |
| [Seven wheels](../results/head.txt) | 80 sampled writes pass. Removing intersite gravity spoils 36 | Establish physical isolation and measure failure rates |
| [Four-bit carry](Carry.md) | 512 fixed-support trials pass and final labels preserve the inputs | Sustain the drive and record through a 58.88 hour addition |
| [Moving line](Line.md) | 424 writes pass across two simulated additions | Include local bending, the loaded mirror assembly and measured reset costs |
| [Programmable routing](../results/torsion.txt) | Discrete schedules route bits and preserve records | Demonstrate continuous motion for entire programs |
| [Optical switch](ExactSwitch.md) | Ideal nonlinear fields implement two restored NAND outputs | A gravitational source and receiver must still connect the stages |

These are separate tests. The four-bit result does not include every disturbance studied on the seven-wheel row.

## Can the waves supply the power?

A complete wave experiment needs a finite parent emission, a compatible carrier at each child, enough signal change in both channels and causal access to the outputs.

* [Conversion](Conversion.md) retunes prepared rays. [Turning the axis](Reversal.md) can change the conserved momentum. [Action conservation](Action.md) still excludes two full-strength copies in the stated linear class.
* [Mixed contrast](JitterLimit.md) rules out arbitrarily weak signed NAND restoration at a fixed regular operating point. [Collapse simulations](Adaptive.md) warn that the pump itself can trap the interaction.
* [Two crossings](Crossings.md) give a bound on selected perturbative terms. A different active geometry would need a joint solution with pump depletion, competing channels and output measurements.
* [Four known pilots](Array.md) admit a calibrated field fit. Unknown launch time, matter response, noise and a causal trigger remain unresolved.

The [paper](../paper/GravityComputer.pdf) develops the argument. The [research index](../Research.md) separates the detailed derivations, numerical records and proof scope.
