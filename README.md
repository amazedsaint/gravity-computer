# Gravity Computer

Hang a wheel by a thin fibre. Bring a weight near one spoke and gravity twists the fibre. Could that tiny turn control a motor, reposition the wheel’s own masses and send a gravitational signal to two more wheels?

**The handoff works in a powered simulation.** Gravity carries the signal between stations. Light measures the twist and electricity turns each wheel. The physical handoff still needs a bench test. Whether gravitational waves alone could do all three jobs remains open.

![Proposed torsion balance with a suspended eight-tip wheel, two independently supported test masses and a laser aimed at a mirror. The equations relate attraction, twist and spot shift.](paper/figures/balance.png)

*Figure 1. A proposed bench test.* The two copper-coloured masses stand on a separate fixture. Only the wheel hangs from the fibre. The drawing shows the incident beam and enlarges the mirror. It omits the returning light, shielding and auxiliary hardware. The positions are schematic.

[Follow one calculation](docs/Guide.md) · [Read the paper](paper/GravityComputer.pdf) · [Explore the research](Research.md) · [Inspect the evidence](docs/Program.md) · [Run the experiments](docs/Reproduction.md)

## What should move on the bench?

**Follow the force.** A fixed mass M attracts a wheel tip of mass m a distance r away with force F = GmM/r². A pull straight toward the axle produces no twist. The tangential part of the force, multiplied by the tip’s distance from the axle, gives a turning moment. Add these moments with their signs to get the gravitational torque τ.

**Watch the mirror.** As the wheel turns through angle θ, the fibre pushes back. At rest, κθ = τ, where κ is the torsional stiffness. The mirror turns with the wheel. The reflected ray turns through twice the angle. A detector an optical distance L from the mirror sees its spot shift by approximately 2Lθ. With L = 50 mm, a twist of one microradian moves the spot by 100 nm.

![Top view of the eight alternating masses and the two fixed seats, followed by the optical path from the laser through a beam splitter to a mirror and back to a split detector.](paper/figures/readout.png)

*Figure 2. Reverse the pull without moving the seats.* The filled tips weigh 450 g each and the open tips 50 g. The two fixed centres lie 84 mm to the right of the axle, 35 mm either side of the horizontal centreline and 45 mm above the tip plane. The reflected angle is exaggerated. The dashed line marks the return when the mirror is at rest in its neutral position.

**Try a reversal.** Put 300 g in the upper seat of the plan view and 200 g in the lower one. Swap them, wait for the wheel to settle and record the spot again. Subtract the second reading from the first and divide by two. This cancels a constant offset. With clockwise rotation positive and κ = 10⁻⁵ N m/rad, the [local two-weight model](docs/Head.md#an-experiment-before-a-powered-gate) predicts

| Half-difference | Prediction |
|---|---:|
| Gravitational torque | −34.032 pN m |
| Wheel angle | −3.403 µrad |
| Spot position at 50 mm | −340.3 nm |

The full spot separation should be about **681 nm**. These are predictions for one wheel in the small-angle approximation. With two equal 250 g masses the neutral tip torque cancels. Repeat blind swaps with unchanged masses and monitor tilt and charge. A signal that follows the act of swapping would undermine the gravitational interpretation. Qualify the loaded fibre and clamps before suspending the wheel.

A successful reversal would show that we can resolve a controlled pull. To compute with it, the wheel must become a source in its own right.

## How a pull becomes a bit

Put a wheel between two neighbors. Each neighbor carries heavy and light masses. Turning it to one of two positions changes which masses pull hardest on the receiving wheel. Call the two positions 0 and 1. Near the middle of its travel, the receiver feels about +97.23 piconewton metres of torque from a 0 and the opposite torque from a 1. Give it a fixed positive bias of the same size.

| Left and right inputs | Two pulls plus the bias, in units of one pull | Bit written |
|---|---:|---:|
| 0, 0 | +1 + 1 + 1 = +3 | 1 |
| 0, 1 or 1, 0 | +1 − 1 + 1 = +1 | 1 |
| 1, 1 | −1 − 1 + 1 = −1 | 0 |

That is NAND. With this one rule and the ability to route and reuse outputs, we can build any finite Boolean circuit. The difficult step is turning a few microradians of motion into a reliable source for two more wheels. A local optical sensor and powered drive turn the receiving wheel to a standard position, +π/8 or −π/8. Its masses now supply the pull that its neighbors feel.

![Seven stations after five writes. The parent writes 1, the children write 0 and 1, and the two loads write 1 and 0 between fixed outer ones.](paper/figures/handoff.png)

*Figure 3. Follow one word through the powered simulation.* The centre of each wheel shows its final bit. The arrows mark which inputs each station reads. Gravity acts in both directions, including between more distant wheels.

1. **Parent.** Start with A = 0 and B = 1 beside the middle wheel. The middle wheel writes P = 1 − AB = 1.
2. **Children.** The wheels that held A and B now read the parent. Their other inputs are U = 1 on the left and V = 0 on the right. The left child writes C = 0 and the right child writes D = 1.
3. **Loads.** The wheels that held U and V each read a child and an outer 1. They must write the opposite of the child’s bit. The left load writes 1 and the right load writes 0.

The [seven-wheel experiment](docs/Head.md#follow-two-independently-loaded-children) tries all 16 choices of A, B, U and V. With equal support weights it passes all 80 simulated writes. Removing gravity between stations spoils 36. The test checks whether each child can move a further load even when the two children give different answers.

## What could fool us?

A motor turns the frame a little when it turns a wheel. In the simulation that reaction corrupts ten writes. Reading each wheel against a suspended sphere cancels the common acceleration when the suspensions match. All 80 writes then pass, including in a [thermal simulation at 300 K](docs/Thermal.md). Removing gravity spoils 36. Try the [moving frame](examples/reference.html) and the [noise controls](examples/stability.html) offline.

How do we measure a tiny difference while both mirrors move? Give each mirror a light spot and subtract the two detector currents. The spots can miss the detectors entirely while the wheel turns. The [finite detector calculation](docs/Readout.md) shows why the last 48 seconds of a read can suffice.

Try a test that needs only two mirrors on a tilt stage. Keep the wheel mirror slightly ahead of its reference. [Inject a one percent gain error](examples/handoff.html) and the reading changes sign. Now [give each detector a turn at both mirrors](docs/BeamSwap.md). Averaging the readings cancels the opposing detector errors for the stationary pair. [Limit the voltage too soon](examples/window.html) and the circuit loses its safety margin.

What if the beam itself dims? Each split detector can measure the total light as well as the difference between its halves. [Multiply each difference by the other total](docs/CrossRead.md). Now both terms dim together. An imbalance between the two halves can still fool this circuit. [Try reversing the reading](examples/shape.html) while the mirrors stay fixed.

There is a catch. The two halves have to see the same illumination. [Read them 100 microseconds apart](examples/budget.html) as the beams flicker at the sampling frequency. A stationary positive twist now gives a steady negative voltage. A [pair of exposures](docs/Sampling.md) half a flicker cycle apart cancels this particular error.

There is also a way to test a beam that flickers irregularly. Open each detector for two milliseconds and measure how closely the two halves agree on when to collect light. [Move one shutter](examples/diffraction.html) and put a short burst at each exposed edge. A delay of 100 microseconds reverses the reading. At 0.8 microseconds the sign survives. The [bench design](docs/Shutter.md) explains how to measure the timing and charge noise.

The wheel turns almost 23 degrees to write. How can it stay still enough to read? Use the [quiet end of the sensing phase](docs/Speed.md). In the mechanical model both mirrors then move less than 10.5 nanoradians over the exposure span under the stated force and thermal guards. With photon noise and timed bursts of light, the simulated receiver makes all 80 writes at 0.8 microseconds of skew. At 100 microseconds it misses 28. [Try changing the alignment](examples/crossings.html).

Even a perfect readout leaves a question. Which force moved the wheel? A separate [electrical imitation](docs/Controls.md) gets every write right with gravity switched off. To test a suspended wheel and reference, first measure drift and vibration. Then add one source. Exchange hidden masses in identical shells, reverse the source, vary the distance and repeat with sham exchanges. The [predicted torque component](docs/Balanced.md#what-to-measure-first) falls from 72.07 to 12.04 piconewton metres in magnitude between 25 and 30 cm.

## Where a correct sum can hide a broken circuit

Open the [four-bit adder](examples/carry.html) offline. Add 15 and 0 with an incoming carry of 1. At tick 16 a wheel holds the carry. At tick 17 that same wheel pulls on the first receiver of the next digit. Finish the addition and the display reads 16.

Turn gravity off. **The display still reads 16.** The local bias and clock give that answer for every input. Look at the two copies of each sum bit and they disagree. Checking the final record catches every one of these false positives.

| Test on two four-bit numbers and one carry bit | Correct sums | Correct final records |
|---|---:|---:|
| All interactions, time-dependent simulation | 512 / 512 | 512 / 512 |
| All interactions, settled approximation in the browser | 512 / 512 | 512 / 512 |
| Remove the pull between wheels 9 and 10 after digit one, settled | 256 / 512 | 0 / 512 |
| Disable gravity, settled | 31 / 512 | 0 / 512 |
| Equalize all tip masses, settled | 31 / 512 | 0 / 512 |

The [35-wheel calculation](docs/Carry.md) integrates motion and voltage through 108,544 writes. The end hubs are 8.5 m apart and the moving masses total 70 kg. One addition takes 58.88 hours including preparation and clearing. Mechanical work is about 381 µJ. A 10 µW optical probe at every station would use 74.2 J in that time, before electrical losses. These figures assume fixed supports.

The extra labels serve a purpose. Three input pairs give the same NAND answer. A reversible interaction must leave enough information elsewhere to tell those pairs apart. The [512 final records](results/carry.csv) recover both operands and the incoming carry before clearing. Preserving a physical history through reset remains an engineering problem.

### Can we use the same line twice?

Give each wheel a spherical reference and put the whole line on a support that can turn. The tips and references now weigh 140 kg. Clear the drives after 15 + 0 + 1, keep all the motion and load 3 + 5. The [moving line](docs/Line.md) displays 16 and 8. Both records match and all 424 writes pass in this simulation at 300 K. Removing gravity spoils 156 writes. Delaying part of the optical readout by 100 microseconds under timed flashes spoils 324.

[Change the size of the adder](examples/line.html). Doubling the word length more than doubles the inertia needed to turn the line. In the model the frame turns as a rigid body. Before trusting that assumption, drive a short rail and measure how much the supports bend relative to each other.

### Is the sign enough?

Let each of seven supports turn on its own bearing. Connect neighboring mounts with springs. The [linked mounts](docs/Mounts.md) pass all 80 writes in the nominal simulation. Make the springs soft and reduce damping. All 80 signs still pass, yet every write misses the required angle by more than 0.001 rad. [Drive the center wheel](examples/mounts.html) to see how vibration can reach the next sensor. A dummy load with no rotating mass pattern should expose the mechanical contribution.

A wheel can also turn under its own weight. Transfer a milligram between opposite tips and tilt the axis by 60 microradians. In the [tilted simulation](docs/Leveling.md) the heavy side rolls downhill hard enough to spoil 36 writes. Balance the tips at the same tilt and all 80 pass. If the entire rail leans together, a [fixed spring adjustment](docs/Leveling.md#can-a-fixed-spring-adjustment-rescue-the-bit) also recovers all 80 in the model. Removing mutual gravity still spoils 36. [Level the apparatus](examples/leveling.html) to see how much room is left for motor error.

What sets the tilt? A wheel hanging from a [flexible fiber](docs/Suspension.md) can stay nearly vertical even when the top clamp tilts. The wrong spring correction then spoils 28 of 80 simulated writes. [Shake the clamp](examples/suspension.html) by one nanometre at 1.44113 Hz. The model predicts 86.13 nm of hub motion. We need to measure how much of that motion reaches the light spot.

Now [follow the reflected beam](examples/receiver.html). Light approaching from the side can mistake a micrometre of translation for a whole bit. At 45° incidence a vibration spoils the voltage margin on 72 of 80 reads even though every wheel reaches its assigned angle. In the [coupled simulation](docs/Moving.md), aiming 0.04° from normal preserves all 80 writes under the tested offset and vibration. Removing gravity between stations spoils 36. The test uses balanced rotors, ideal guides and one sampled noise sequence.

What holds the mirror? A [500 g support](docs/Head.md) placed on the same side at all seven stations can bias the central reading by −115.487 pN m, more than a neighbor's pull. [Divide it between two seats](examples/head.html) and the torque on the neutral tip ring cancels. With a suspended glass mirror and two equal weights the powered model passes 80 writes. With all the weight on one side it misses 28. The first bench test is to reverse the weight and measure the twist before connecting the motor.

## Could spacetime supply the power too?

In empty space Einstein’s vacuum equation reads Rμν = 0 in the absence of a cosmological constant. A wave changes the geometry through which other waves travel. That nonlinearity gives us a place to look for logic. A reusable wave gate would have to take energy from a finite supply and send two correctly shaped waves to the next gates.

Start with a 600 Hz output. One [four-wave interaction](docs/Resonance.md) needs two 800 Hz inputs and two 500 Hz inputs to produce that output again. A [time-dependent gravitational field](docs/Conversion.md) produces those frequencies on four prepared beams. A conserved combination of direction and frequency prevents the generated output from taking any of those paths directly. [Turning the axes](docs/Reversal.md) can match one input. A separate [conservation law](docs/Action.md) still limits each of two equally served, independent outputs to 1/√2 of the incident signal difference for linear converters preserving positive wave action.

A different geometry keeps all six carriers at one frequency. The two desired interactions share a pump, so [a third interaction](docs/Exchange.md) can transfer energy between the outputs. In a reduced model, an intensity-dependent frequency shift can prevent both amplitudes from reaching the target band together at any time. [Two fixed offsets](docs/Detuning.md) recover both magnitudes across a 5% input band for one specified shift law. Phase errors survive. The offsets and pulse shapes still need a physical derivation. [Try the wave experiment](examples/stability.html).

To see what the next receiver gets, align each child with one outgoing wave and turn all its pumps with it. The [rotated children](docs/Handoff.md) accept both carrier directions. A turn of the receiving axes changes the measured phase by twice the angle. One arrangement avoids extra resonances for three cells and admits two when repeated across seven. Another passes that geometric test for 31 cells, at the cost of a much smaller margin in direction. What happens between the two centers depends on the shape of the pulse.

Follow a [finite 900 Hz packet](docs/PacketLink.md) for 100 seconds in empty space. Both children can see enough of the signal in this model. The price is a receiving disk 3.79 million kilometres in radius and a clock that tracks the phase across it. Extend the flight and the spreading wave misses the target. We can calculate what a detector would measure for a chosen pulse. We still need to show that the parent generates that pulse and that each child's pumps use it directly.

We can also let two crossing pump waves select the signal directly. In [weak wave mixing](docs/Shape.md), the pumps sample a whole line through the incoming pulse. Keep making the same turn and the pulse gets thinner at every crossing. [Alternate the turns](examples/shape.html) and its widths stay bounded on every path from a round seed. The amplitude still falls. Even the best input loses more than a fifth of its norm in two selections before accounting for the small physical coupling.

A pumped child can send energy back into the wave that drives it. [Connect both children](examples/budget.html) and watch the two link levels rise in the stronger simulation. The [sixteen-wave calculation](docs/Budget.md) also sets a limit on what the pumps can do. For a specified range of weak fields even the strongest child output stays below 0.04% of the incident amplitude norm. The estimate allows depletion and exchange between outputs. It assumes straight rays and a specific set of resonances.

What if the pumps make every output bright? Run the experiment twice, changing only the input. [Follow the difference](docs/Diffraction.md) between the two outgoing waves. In a weak cubic model with diffraction, the difference at each of four terminals is at most 14/51 of the original. Even [a whole generation of receivers](examples/diffraction.html) loses the message as the tree grows. The full Einstein interaction could behave differently. The next question is what the actual gravitational field delivers while the pumps are still acting.

Take one 900 Hz signal and six pumps. Two pumps meet the signal and each receiver brings two more. [Follow the emitted field through both crossings](docs/Crossings.md). At a fractional bandwidth radius of 0.001 and a total pump budget of 2.862 × 10¹⁹ J, the weaker of the two fifth-order responses carries less than 2.357 × 10⁻⁶³ of the signal amplitude norm. The bound holds for every delay. It applies to these directions and these terms in Einstein’s equations. Higher orders remain open.

A bright spot can also appear because a beam turns. In a [nearly head-on encounter](docs/Transfer.md) one pump scatters a probe. The probe may change direction while gaining very little energy. [Halve the bandwidth](examples/line.html) and the bound on the cubic interference in the whole beam falls by four. The ceiling on transfer to two empty angular channels stays the same. What if the bit controls the stronger beam? [Change either input or both](docs/Transfer.md#could-a-weak-signal-steer-a-stronger-probe). Count both beams against a total budget of 2.862 × 10¹⁹ J per word at 900 Hz. For the selected cubic term the weaker output difference is below 4.613 × 10⁻²⁹ of the combined input difference. Both receiving patches start empty in this calculation.

What if both receivers start bright? Move a pump pulse sideways by 30,000 km while holding a gravitational probe fixed. At 900 Hz, fractional radius 0.002 and the same total energy divided equally, the [weaker outgoing field change](docs/Bright.md) is below 1.248 × 10⁻²⁸ of the pump change in this cubic channel. Comparing the two placements removes a common phase that complicates the absolute field. [Move the pump](examples/mounts.html) to see what this estimate allows.

A frequency meter can also mistake redistribution for gain. [Narrow its band](examples/leveling.html) by averaging the probe for longer. The [energy calculation](docs/Passband.md) puts an upper limit on the interference for every averaging time. If the selected band and the rest of the beam both gain, the smaller gain is below 5.174 × 10⁻¹⁶ J in this example. Reading at a single clock setting can give a different answer.

For a detector that opens only briefly, even a small delay can move energy out of view. [Four early pulses](docs/Arrival.md) let each direction follow its own delay to first order. [Try the clock](examples/suspension.html) with arrival offsets of 1, 2, 3 and 4 ns. The predicted shift between two pilots is 1.99 ns. Those readings must reach the detector before it opens.

How big a dish would collect half of one timing pulse? A narrow range of directions spreads the wave over a vast area. At up to 900.9 Hz and 0.1 milliradian half-angle, a [flat collecting disk](docs/Collector.md) needs a radius above 883,338.61 km in a scalar model. A clock might work with much less wave power. We still need its sensitivity and propagation time.

Can that small fraction tell us which pulse arrived? If four known patterns overlap on a 79,602 km radius disk at 900 Hz, a receiver tuned to one can pick up 74% of another's amplitude. [Fitting them together](docs/Array.md) separates the patterns. It also magnifies errors. We need a phase reference, a noise measurement and a way to finish the fit before the trigger is due.

## What can we test today?

The balance experiment tests whether gravity carries a signal. A [two-multiplier circuit](docs/Tabletop.md) tests how a powered receiver can restore it. The estimated parts cost is USD 55–145 excluding instruments. The [optical model](docs/ExactSwitch.md) shows how energy from a pump can restore a signed field. A [finite gravitational source](docs/Emission.md) can also produce optical readings in a linearized model, but [elastic echoes](docs/Bar.md) can reverse the receiver response. None of these optical or electrical tests alone sends a gravitational answer to the next gate.

The [research guide](Research.md) connects these experiments to gravitational collapse, resonant scattering, reversible computation and programmable circuits. The [evidence ledger](docs/Program.md) separates mathematical results, simulations and measurements still needed.

## Try a calculation

Install the [research SDK](SDK.md) with Python 3.10 or newer. The [release downloads](https://github.com/amazedsaint/gravity-computer/releases/latest) include a Python wheel and the complete source archive. The [download checks](SDK.md#match-a-result-to-the-research-record) connect a run to the exact source commit. From the source directory, run

~~~sh
python3 -m pip install '.[transport]'
gravity-computer add 5 3
gravity-computer balance --clip-first
gravity-computer wave --length-m 1e13 --json
gravity-computer packet 111 --fixed
gravity-computer budget --json
gravity-computer sample --single
gravity-computer tree --json
gravity-computer shutter
gravity-computer crossings --json
gravity-computer read
gravity-computer line --words 2 --json
gravity-computer forward
gravity-computer dither --json
gravity-computer bright
gravity-computer leveling --json
gravity-computer passband --seconds 3600
gravity-computer suspension --json
gravity-computer pilots --delays-ns 1 2 3 4
gravity-computer spot --incidence-deg 0
gravity-computer collector --json
gravity-computer head --imbalance 0
gravity-computer array --size .15 --json
~~~

Start with the sum. The circuit computes 8 with 53 gates and 42 paid pulses. The [SDK guide](SDK.md) explains how to recover its inputs and how to read each failure control.

| Question | Commands to try |
|---|---|
| Can the light spot report a wrong bit? | balance, sample, shutter, read, spot |
| What moves a loaded wheel? | dither, leveling, suspension, head, line |
| Does the emitted wave fit the next receiver? | wave, packet, passband, pilots, collector, array |
| Is there enough energy for the next stage? | budget, tree, crossings, forward, bright |

The sum and the receiver geometry commands work with a standard Python installation. The guide identifies the experiments that need numerical libraries.

~~~python
from gravity_computer import add

run = add(5, 3)
assert run.bits() == "1000"
assert len(run.trace.recover()) == 42
assert abs(run.energy.residual) < 1e-12
~~~

The full research replay also uses a C++17 compiler, Lean and the files in the source archive. The [reproduction guide](docs/Reproduction.md) gives individual commands for every experiment.

To inspect a final record without running a trajectory, use this Python example. Wheel positions are classified only at the end.

~~~python
import csv
from gravity_computer.carry import recover

with open("results/carry.csv", newline="") as stream:
    trial = next(r for r in csv.DictReader(stream)
                 if (r["a"], r["b"], r["cin"]) == ("15", "0", "1"))
print(recover(list(map(int, trial["final_labels"]))))  # (15, 0, 1, 16)
~~~

[SDK examples](Research.md#run-the-research-sdk) · [CPU verification](results/verification.txt) · [Real analysis proofs](docs/Proof.md) · [Paper source](paper/GravityComputer.tex)

## License

The code and proofs use the [MIT license](LICENSE). The paper, its source and original figures use [CC BY 4.0](paper/LICENSE.md).
