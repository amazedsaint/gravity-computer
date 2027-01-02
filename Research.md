# How far can gravity carry a computation?

A receiving gate has no way to know how impressive the calculation at its source was. It feels a force or encounters a wave. Everything we claim about reuse has to be visible in that arriving signal.

Here is the experiment we use throughout. Two inputs A and B set a parent gate. Its output P is zero only when both inputs are one. Let a left child combine P with U and a right child combine P with V. With A, B, U, V set to 0, 1, 1, 0 the parent should become a one, the left child a zero and the right child a one. Attach a further load to each child. If either child requires someone to read and reconstruct its answer, the chain ends there.

[Work through those five writes](docs/Guide.md) · [Read the paper](paper/GravityComputer.pdf) · [Run the SDK](#run-the-research-sdk) · [Reproduce a calculation](docs/Reproduction.md) · [Inspect the evidence](docs/Program.md)

## Three questions for any proposed gate

**Where is the bit?** We must be able to describe a set of acceptable physical inputs before the experiment. For a wheel these are ranges of angles and velocities at a specified time. For a wave they include the shape of the pulse and the phase seen by the receiver. If the output lands outside that set, a detector may still give the right answer once.

**Where does the energy come from?** A small twist can steer a much larger electrical supply. A gravitational wave might steer a strong pump. To demonstrate gain, change the data while keeping the pump preparation fixed and measure the change at both outputs. Focusing a bright beam into a small spot can increase the peak at one detector without increasing the total signal available to two loads.

**Where does the information go?** Three input pairs give the same NAND answer. The two output copies cannot tell those histories apart. In reversible evolution something else must. We start with the [minimum record](#where-does-the-past-go) and an explicit mathematical gate to make the requirements precise. Then we can ask what the force laws actually supply.

| Question to follow | Starting point | What carries the result onward? |
|---|---|---|
| Can the same object sense and transmit? | [A wheel becomes a source](#a-wheel-becomes-a-source) | The gravitational field of the displaced masses |
| Can the field itself restore a bit? | [The signal made by two waves](#the-signal-made-by-two-waves) | A selected outgoing gravitational mode |
| Can a pump pay for two copies? | [Energy, focusing and escape](#energy-focusing-and-escape) | Radiation that reaches both receivers in time |
| Can a carrier return to the gate? | [From a local product to two paths](#from-a-local-product-to-two-paths) | Two finite fields with the required directions, phases and action |
| Can light or electronics close the loop? | [Reading the field with matter](#reading-the-field-with-matter) | A powered material receiver that must still drive a gravitational source |
| What can we program? | [Try the programmable circuit](#try-the-programmable-circuit) | A specified reversible transformation and an explicit history |

## Where does the past go?

For bits a, b, NAND gives y = 1 − ab. Three different histories give the same answer.

| Inputs | Left copy | Right copy | One possible record |
|---|---:|---:|---|
| 00 | 1 | 1 | A |
| 01 | 1 | 1 | B |
| 10 | 1 | 1 | C |
| 11 | 0 | 0 | A |

If the full evolution is reversible, the identical copies cannot tell us which of the first three rows happened. At least three distinguishable record states are necessary. The table proves three suffice given the answer. One extra binary digit cannot do it. The simulator keeps more information so that it can also recover small analog errors.


A record answers the information question, but it leaves the strength of the output unspecified. The construction below assigns a norm to each pulse and pays for both copies. It is a mathematical target for the physical experiments.

### How the programmable gate works

Use two amplitudes per bit, 0 = (1, 0) and 1 = (0, 1). Zero has its own pulse. A wave with both amplitudes zero lies outside the code.

A [direct spectral example](docs/Spectral.md) takes m<sub>ij</sub> = &#124;a<sub>i</sub>&#124;<sup>8</sup>&#124;b<sub>j</sub>&#124;<sup>8</sup>. On clean inputs exactly one of these four products is one. Put ϕ(m<sub>11</sub>) on the zero rail and ϕ(m<sub>00</sub> + m<sub>01</sub> + m<sub>10</sub>) on the one rail. The four restored products identify the history. This computes NAND, but with equal weights the two copies and the recorded input cost three units for two supplied. Run `python3 -m examples.spectral` to see how the restoring polynomial controls noise.

The [programmable gate](gravity_computer/core.py) changes the rule to balance energy explicitly. Write h = (a<sub>0</sub>, a<sub>1</sub>, b<sub>0</sub>, b<sub>1</sub>) and E = ‖h‖<sup>2</sup>. Form two weights

<p align="center"><img src="docs/equations/9b19f2ad7c346106318f.png" alt="B_(0)=a_(1)^(2)b_(1)^(2),  /  B_(1)=a_(0)^(2)b_(0)^(2)+a_(0)^(2)b_(1)^(2)+a_(1)^(2)b_(0)^(2)." width="238"></p>

The first counts the one pair that makes NAND zero. The other counts every way to make it one. Send the normalized direction to both children. Route the remainder into a separate record.

<p align="center"><img src="docs/equations/2df3cee4823a9e1bcb08.png" alt="o_(L)=o_(R)=(B)/(‖B‖),G=√(1−(2)/(kE))h." width="361"></p>

Here k is the compression factor. In this model a pulse with the same normalized amplitude lasts 1/k as long at the next level, so it costs 1/k as much. Assume nonzero operands, positive summed amplitude and E &#62; 2/k. The balance and inverse are exact.

<p align="center"><img src="docs/equations/dbe040dbc8f1230112b4.png" alt="E=‖G‖^(2)+(2)/(k),h=G√(1+(2)/(k‖G‖^(2)))." width="377"></p>

For ideal inputs at k = 8, two units enter. Each child receives 1/8 and the record takes 7/4. Reversal uses that record. The children have no access to it.

**Restoration.** Let each active amplitude lie between 0.9 and 1.1 and the inactive one have magnitude at most 0.05. The unwanted power fraction relative to the wanted rail is at most r = (0.05/0.9)<sup>2</sup> = 1/324. The wrong output weight divided by the right one is at most 2r + r<sup>2</sup> &#60; 1/160. After normalization, each output is within 1/160 of the ideal vector. It qualifies as the next input.

The [flow experiment](experiments/modal/modes.py) implements the map using a real differential equation with a complex Hamiltonian extension. For the symmetric output mode s starting empty,

<p align="center"><img src="docs/equations/9be0d6372c1573f7df70.png" alt="s^(˙)=√(2/k)(B)/(‖B‖),  /  h^(˙)=−h(s⋅s^(˙))/(‖h‖^(2))." width="167"></p>

The two derivatives cancel in d(‖h‖<sup>2</sup> + ‖s‖<sup>2</sup>)/dt. The input direction remains fixed and one unit of time gives the gate above. This interaction is an explicit assumption. A derivation from Einstein's equations is missing.

### Can we keep computing with a finite supply?

At each level every gate has two outputs. Each child also needs one new operand. With ideal pulses, a full tree through level d, counting the root as level zero, costs

<p align="center"><img src="docs/equations/1e370565915e3dbcfb58.png" alt="E_(d)=2+∑_(j=1)^(d)(2/k)^(j)⟶2+(2)/(k−2)(k&gt;2)." width="406"></p>

At k = 2 the price grows by one per level. At k = 8 it approaches 7/3. The [numerical replay](experiments/modal/tree.cu) integrated 131,071 gates over 17 levels for each of k = 4, 8, 16, 64. All gates passed at all tested step counts. At 64 integration steps per gate the worst output error was below 0.003077.

A second complication appears in real programs. A NAND reverses order in both inputs. If all variables arrive together and every wire takes exactly one step per gate, every even layer is monotone and every odd layer is antitone. XOR goes 0, 1, 0 along 00, 10, 11. It needs another timing option. Our [compiler](gravity_computer/programs.py) charges for later copies of the inputs.

For example, set t = NAND(a, b). Use one copy of t with a and one with b. NAND those results together to get XOR. A half adder recomputes t and feeds both copies to another gate to obtain carry at the same time as the sum. The six-gate half adder costs 2 + 4/k.

| Adder width | NANDs | Paid pulses | Ideal energy supplied at k = 8 | Energy per answer port |
|---|---:|---:|---:|---:|
| 2 bits | 23 | 18 | 2.817383 | 3.81 × 10<sup>−6</sup> |
| 8 bits | 413 | 342 | 2.902494 | 5.55 × 10<sup>−17</sup> |
| 32 bits | 7,013 | 5,958 | 2.902494 | 2.49 × 10<sup>−60</sup> |

The [adder derivation](examples/README.md#why-the-energy-curve-flattens) shows why the cost flattens. This schedule uses 7n<sup>2</sup> − 5n + 5 gates for n ≥ 2 and each answer costs k<sup>−(2n+2)</sup>. Every fixed positive detection threshold eventually loses the answer. Timing and routing are assumed. The energy calculation supplies no method to read an infinite computation.

## A wheel becomes a source

Start with Newton's law. A mass M attracts a mass m a distance r away with force GmM/r². A wheel turns only under the component perpendicular to the radius. The useful torque is the sum over every pair of masses. The [balance calculation](docs/Balanced.md) includes the pulls from distant wheels as well as those from the intended neighbors.

Eight masses alternate around each wheel, 450 g then 50 g at a radius of 10 cm. A neighboring wheel turned to one of two angles, ±π/8, exerts approximately ∓97.23 pN m on a neutral receiver at 25 cm spacing. Write s and t for the two signs, with +1 meaning true. A fixed positive bias gives a net torque close to 97.23(1−s−t) pN m. Only the pair of true inputs makes it negative.

With stiffness 10⁻⁵ N m/rad one bias unit corresponds to 9.723 microradians. An optical measurement and local electrical feedback turn that small displacement into a turn of nearly 0.393 radians. The drive replenishes the motion. The wheel's new mass distribution supplies the next gravitational field. The [torsion model](docs/Torsion.md) shows how a clock can change the role of a site without testing the input bits. [Try one register exchange](examples/torsion.html).

The [two-ended balance](docs/Torsion.md) and the eight-tip wheel use different dimensions and clocks. The former has a [52.55 minute tick](docs/Torsion.md#how-closely-must-the-damping-be-tuned) with a 4% damping tolerance. At twice critical damping, [320 of 1,280 writes fail](results/damping.txt). In the eight-tip design, both stored orientations put the outer shells in the same places. The heavy and light cores exchange positions. Compare the [force check](results/torsion_check.txt), [routing schedule](results/torsion.txt) and [half-adder energy ledger](results/balanced.txt).

### What else moves when the wheel turns?

The mounting takes the reaction torque. In a [seven-wheel model](docs/Yaw.md) this changes the sign of the parent for two input words, taking all four downstream writes with it. A suspended sphere is useful because its orientation drops out of its gravitational potential. Its suspension still responds to frame acceleration. Subtracting its angle cancels that acceleration at matched response. Its attraction on the tips remains in the model.

| Readout or control | Wrong writes among 80 | Inference |
|---|---:|---|
| Wheel relative to frame | 10 | Support reaction can determine the bit. |
| Wheel minus matched reference | 0 | The shared motion cancels in this model. |
| Differential read, gravity removed | 36 | Local power and clock alone lose input dependence. |
| Reference at 60% of the wheel rate | 16 | The response of the reference matters. |

[Compare both motion solvers](results/yaw.txt) · [Check the tolerances](results/yaw_bounds.txt) · [Move the reference](examples/reference.html)

A thermal fluctuation can enter twice. Motion changes the torque on other wheels, while relative motion changes the optical reading. With the [specified equilibrium baths](docs/Thermal.md), the two guards needed to protect one word have a combined crossing probability below 1.2 × 10⁻²² at 300 K. The logic uses the remaining margin of the powered latch. The [30-state simulation](results/thermal.txt) exercises three time steps on common noise paths. It cannot determine whether a real suspension has the assumed distribution. Measure the differential noise and response to yaw before interpreting that number.

The [split detectors](docs/Readout.md) test how to measure that difference. During a write both spots can leave their detectors. During the final read interval both spots return near the center, where the calibrated difference has a bounded slope. The [calculation](results/readout.txt) gives a signed voltage above 12.62 in units of 51.7 mV under the specified error limits. At 440 µrad a deliberately biased pair of amplifiers reverses the signal. [Try that control](examples/handoff.html) before trusting the signs.

The error can belong to the detector or travel with the beam. [Switch the optical paths](docs/BeamSwap.md) so each detector compares both mirrors. With opposing one percent detector errors the corrected target is 13.039. Limiting each reading first gives only 7.821. An imbalance on the beams themselves still reverses the sign. The [stage calculation](results/beam_swap.txt) makes a separate prediction for each failure.

When an error follows the beam, each detector can measure how much light arrived as well as how far the spot moved. [Cross multiplication](docs/CrossRead.md) makes both terms contain both beam powers. With opposing one percent illumination changes the predicted voltage target is 12.828787. A 600 ppm imbalance within the detectors at 98% illumination gives −1.559888. This test can be run with a common tilt stage before building a balance.

Beam powers cancel from the sign only when both halves see matching illumination. A [timing experiment](docs/Sampling.md) reads the two halves 100 µs apart under 100 Hz ripple. A stationary positive twist then gives −2.303923. Two exposures 5 ms apart give 12.830070. The [finite exposure check](results/sampling.txt) allows mirror motion but leaves little room for electrical drift.

For arbitrary flicker within ±2%, [open both halves for 2 ms](docs/Shutter.md). The important measurement is the area where the two normalized shutter responses disagree. A displacement of 0.8 µs between ideal boxes gives at most 8.163199 ppm relative imbalance. The [optimal taper](results/shutter.txt) gives 8.081083 ppm. At 100 µs, two timed bursts instead give −11.285577. Allowing 100 µrad/s of mirror motion leaves less than a millivolt of guaranteed latch margin under ideal counting. The suspension determines how much of that speed allowance is needed.

### Can the wheel stay quiet long enough?

Follow the [mirror velocities](docs/Speed.md) throughout the five final read windows. The actuation and equilibrium bath bounds together put both mechanical mirrors below 5 µrad/s on the stated events. With 97.23 nrad of independent pointing error per spot, the conditional final level exceeds 10.41539. Ten suffices. In [80 simulated writes](results/speed.txt) with photon noise, 0 fail at 0.8 µs skew, 36 with gravity removed and 28 with timed light bursts at 100 µs skew. [Change the pointing error](examples/crossings.html) to see how this margin depends on nanometre alignment.

### Which force carried the information?

An [electrical imitation](docs/Controls.md) gives every correct write with gravity absent. A blinded mass exchange makes a stronger test than a truth table. Keep the conducting shells fixed and independently reverse source orientation and the mass contrasts in source and receiver. The torque component odd under all three operations should change from −72.07 pN m at 25 cm to −12.04 pN m at 30 cm. Sham exchanges, charge and tilt measurements bound other effects with the same symmetry. [Try the reversals](examples/controls.html).

### From five writes to a carry

The [nine-wheel half-adder](examples/balanced.html) has to output both sum and carry under load. The [35-wheel adder](docs/Carry.md) goes further. The carry wheel that finishes one digit stays in place and becomes an input to the next. The 512 trials of this schedule assume fixed supports.

All 512 combinations of two four-bit operands and an incoming carry pass the coupled equations through 108,544 writes. Each [final record](results/carry.csv) identifies the input before clearing. At 58.88 hours per addition, a small leakage current matters throughout the run. The 381 µJ of net mechanical work is only one cost. Continuous optical probes would consume 74.2 J before electrical conversion losses. The [control table](results/carry.txt) shows why the displayed sum alone can be misleading. [Break a single carry link](examples/carry.html).

### Can the support keep moving between calculations?

The [moving line](docs/Line.md) has 35 wheels, 35 spherical references and one yaw mode. Their orbital inertia alone is 892.5 kg m². The reaction at a hub depends on the ratio of total spin inertia to the frame inertia. Bounding that ratio and the tails of the mechanical response gives one set of margins for every width from four bits upward under the rigid model. The [rational checks](results/line_bounds.txt) give a signed gap above 0.7181B before pointing errors. The conditional thermal and counting risk per four-bit addition is below 4.834 × 10⁻²¹.

[Two successive additions](results/line.txt) give 16 and 8 without restarting the mechanics. All 424 writes pass. Removing gravity spoils 156 writes and an adverse shutter delay spoils 324. The [resource calculation](examples/line.html) includes 148.38 J per word for continuous probes at four bits. The rail must keep local bending and its own gravitational pull within the torque budget.

### What if neighboring mounts turn by different amounts?

The [linked-mount model](docs/Mounts.md) pins the hub centers and lets each turn independently. Gravity sees the absolute wheel angles and optics sees their motion against the mount. In [80 simulated writes](results/mounts.txt) the nominal design passes all, while 36 fail with gravity removed. With a soft support at unit mechanical frequency and damping ratio 0.02, all signs pass but every angle falls outside the reuse tolerance. The [analytic guard](results/mount_bounds.txt) gives a nominal signed gap above 0.7086B. [Drive the center wheel](examples/mounts.html) at 5 mHz. The model predicts 0.087022 nrad of mechanical leakage in the neighbor with a 0.01% reference mismatch. Test that transfer before attributing a real signal to gravity.

What holds each pin in place? [Survey the settled assembly](docs/Leveling.md), including any spring preload. Static center errors of 2 µm, rotations of 3 µrad and one milligram transferred between opposite tips leave 3.9725 pN m for other sensing errors. With 60 µrad of tilt the [simulation](results/leveling.txt) misses 36 writes. Balancing the tips brings the count to zero. When the entire rail tilts together, a fixed spring adjustment also passes all 80 writes at either tilt sign. The remaining wheel allowance is 1.2765 pN m after charging the spring reaction to the mount. A 0.20 mm torsion fiber with the chosen modulus would have to be 2.529 m long and sustain 776 MPa under the tips and ballast alone. Its lateral motion still has to be controlled.

A [hanging wheel](docs/Suspension.md) changes this test. A taut fiber bends near its clamps, so the axis of the spindle need not follow the upper mounting angle. On vertical stations the spring correction for a rigid +60 µrad tilt spoils 28 of 80 simulated writes. At fixed torsional stiffness, length times tensile stress squared is fixed. The proposed clearance demands at least 1.2765 GPa. At 150 µm diameter a 1 nm horizontal drive at 1.44113 Hz moves the hub by 86.13 nm. Measure the optical response to this motion before treating a yaw margin as a detector margin.

A [moving mirror](docs/Moving.md) can report a false bit. At 45° incidence its spot moves 1,414 nm per micrometre of normal translation at neutral. One neighbor moves it by 972 nm. For a beam within 0.04° of normal the extra shift stays below 8.42 nm in a specified pose range. The simulation couples transverse forces and moments, yaw and timed beams at seven stations. With a common 1 µm offset and 20 nm vibration amplitude the nearly normal beam preserves 80 writes in a noisy sample. Removing intersite gravity costs 36. With oblique light, vibration alone can lose 72 voltage margins while preserving all final angles. A ray aimed 4 mm off axis and 30 mm high also passes at 0.004°. Its conditional pointing bound is 9.431 nm. The mirror mass, guided motion and optical clearances still need testing.

The [weight beside the mirror](docs/Head.md) can dominate the torque. With a single 500 g load per station the central tip ring feels −115.487 pN m. Splitting the mass equally between reflected seats cancels this at neutral. The [direct torque budget](results/head.txt) stays below 3.30 pN m under explicit pose and mass limits. A 148.5088 mg four-vane mirror shifts the suspension point and moves the upper transverse mode to 1.583 Hz. With the split load the seven-wheel simulation passes 80 writes. Concentrate the mass on one side and 28 fail. Remove intersite gravity with balanced masses and 36 fail. Reverse the weights independently of the motor on a torque balance before attempting the powered test.

The [185-site register program](docs/Torsion.md#programming-routing-and-an-obstruction) answers a different question. Its general routing schedule can express circuits beyond this adder. The 256 operand pairs there use zero incoming carry and discrete updates. A long analog run needs separate retention, power and stray-force measurements.

## The signal made by two waves

The wheel model separates the force carrying a bit from the energy restoring it. Could both come from the gravitational field? In vacuum with zero cosmological constant the Ricci tensor vanishes. It contains products of derivatives of the metric as well as second derivatives. Consequently the sum of two wave solutions usually fails to solve the equations. The correction caused by their overlap is a possible signal.

Call the four output fields Y₀₀, Y₀₁, Y₁₀ and Y₁₁. Any response of the form “background plus a contribution from A plus a contribution from B” cancels in Y₁₁−Y₁₀−Y₀₁+Y₀₀. NAND survives that subtraction. This simple check explains why a receiver can identify the input words even when very little of the required nonlinear operation took place.

### Two receivers can read NAND

Imagine two microphones tuned to the same note. Arrange for neither incoming wave to play that note on its own to first order. Their interaction can still produce it. Put back a tiny, controlled amount of the note in each input. Now the receivers hear both the product of the two bits and a small contribution from each.

In this experiment the microphones are mathematical tests of the gravitational field. Put two compact waves in separate balls. Bit 0 means a positive launch, bit 1 a negative launch. Denote the two signs by a, b. The same launch coefficients are used for every pair. For a suitable clock and detector the leading response can be made proportional to

<p align="center"><img src="docs/equations/a6ba19dde683921b0a58.png" alt="ab−a−b." width="119"></p>

Try 00. Both signs are positive, so the result is 1 − 1 − 1 = −1. Try 11. Both signs are negative, so the result is 1 + 1 + 1 = 3. Read negative as bit 1. Both receivers compute NAND.

| Input bits | Leading response | Desired bit | Measured balanced projection in units of 10⁻⁹ |
|---|---:|---:|---:|
| 00 | −1 | 1 | −1.846 |
| 01 | −1 | 1 | −1.890 |
| 10 | −1 | 1 | −1.881 |
| 11 | 3 | 0 | +1.900 |

The last column uses a further change. Rotate both launch polarizations by the same small angle in their two-dimensional space. Each wave now contributes a term proportional to the square of its own sign. Since a<sup>2</sup> = b<sup>2</sup> = 1, these contributions can supply the missing constant. This gives the signed NAND rule

<p align="center"><img src="docs/equations/5e3d86924576e78d0fbb.png" alt="y=(ab−a−b−1)/(2)." width="197"></p>

**What the proof says.** The pulses have finite total mass, identical across the four rows. At receiver width 7/8 the wave fronts first meet the detector together at time 5/8. At an excess time δ the mixed term starts as a positive constant times δ<sup>49/2</sup>. Fix a sufficiently small positive δ, then take the launch strength sufficiently small. A computer-assisted bound on the one-wave contribution lets us choose the launch controls so that the two projections give exactly the same magnitude with sign y. The two receiving regions are related by symmetry. The proof supplies no practical minimum signal.

**What the experiment says.** The last column is a separate nonlinear test at time 1.97 and width one. A launch of 0.01 produces a reading of roughly 1.9 × 10<sup>−9</sup>. Both receivers get the signs right at widths 1, 0.75 and 0.5. A change of just 2 × 10<sup>−6</sup> in opposite directions in the two small launch components spoiled a sign in a separate coarse test.

**Why this still cannot run a second gate.** The scalar answer is about five million times smaller than the launch. The shape is wrong too. Even if someone supplied a perfect gain, varying one launch by ten percentage points changed one normalized answer by 14.3 points. The calibrated weak gate cannot preserve a bounded set of positive and negative amplitudes of nonzero width containing the clean levels under the same scalar feedback rule. Other ways of encoding a bit remain open.

Follow the [polarization choice](docs/NullGeometry.md) and [first-contact derivation](docs/FirstContact.md). The [single-wave proof](docs/SingleSource.md) and [interval calculation](docs/SelfCertificate.md) explain equalization. The [quadratic comparison](docs/QuadraticCheck.md) and [full collision tests](docs/Receiver.md) check the predictions at a later time. The [reuse bound](docs/WeakGate.md) states precisely which gates it excludes.

To audit all 112 evolutions and 1,152 recorded readings with the Python standard library, run

~~~bash
python3 tools/receiver_audit.py
python3 tools/perturb_audit.py
~~~

### A localized collision in three dimensions

Imagine two balls containing gravitational waves. Each bit reverses the sign of one wave. The four possible messages have exactly the same total mass. They differ in phase. The waves initially occupy two separate regions. Their gravitational field extends beyond the balls.

The [constraint calculation](docs/Constraints.md) constructs matter-free initial data. With two compact transverse, trace-free tensors and signs a, b ∈ &#123;−1, 1&#125; the equations reduce to

<p align="center"><img src="docs/equations/eab62412b685451618b3.png" alt="P=ε(aT_(L)+bT_(R)),  /  γ=ψ^(4)I,K=ψ^(−2)P,  /  Δψ=−&#124;P&#124;^(2)ψ^(−7)/8,ψ→1." width="290"></p>

Because the balls do not overlap, changing a sign leaves &#124;P&#124;<sup>2</sup> unchanged. The equation for the spatial metric is identical in all four cases. At unit launch amplitude we estimate an ADM mass of 0.000622076 in geometric units. The finite-mass argument is analytic. The decimal is numerical.

**First experiment.** Put the balls on the x axis and the two receiving regions on the y axis. Reflect the entire arrangement through the plane of the page. In the symmetric layout this reverses both input waves and both readings. Inputs 01 and 10 must then give opposite readings. NAND needs both to give the same nonzero answer. This particular gate fails even if gravity is strongly nonlinear.

**Second experiment.** Tilt one wave. Now the reflection argument no longer applies. To see whether the waves actually interact, measure the part of a receiver's signal that requires both inputs.

<p align="center"><img src="docs/equations/f9a73b99b6a671e9b976.png" alt="M=(p_(00)−p_(01)−p_(10)+p_(11))/(4)." width="261"></p>

Any sum of two independently propagated signals gives zero. A restored signed NAND needs M = ε/2. The [3D calculation](docs/Interaction.md) integrates the first nonlinear contribution to this quantity using the vacuum equations. It tests each complete signed template with a projection. This is one necessary condition for a child to accept the wave.

| Compression | Left interaction coefficient | Right interaction coefficient |
|---|---:|---:|
| 1× | −2.14e−5 | −1.21e−5 |
| 2× | −2.39e−5 | −7.96e−5 |
| 8× | −2.86e−7 | −1.09e−6 |
| 16× | −1.90e−8 | −7.26e−8 |
| 32× | −1.20e−9 | −4.61e−9 |

Multiply these coefficients by ε<sup>2</sup> for the quadratic contribution. At 8× compression with ε = 0.1, the larger magnitude is about 1.09 × 10<sup>−8</sup>. The target is 0.05. Higher orders have no certified error bound here. We have not run two gravitational child gates on these readings.

**Why does compression hurt?** Each input shape is a third derivative of a smooth compact pulse. It ignores a background that is constant, linear or quadratic in space. Three integrations by parts give an exact bound on how much a fixed smooth field can resemble a smaller copy.

<p align="center"><img src="docs/equations/978118301e8c08e63260.png" alt="&#124;p&#124;≤(I)/(N)(D_(3))/(k^(4))." width="140"></p>

Here N is the squared norm of the unit template, I is the integral of its scalar seed, and D<sub>3</sub> bounds the corresponding third spatial derivative of the field in the receiving ball. Doubling compression raises the required derivative scale by a factor of 16. A collapse that generates increasingly fine structure could evade a fixed derivative budget.

Run the [two geometries](experiments/localized/constraints.py) with `python3 experiments/localized/constraints.py`. The [interaction instructions](docs/Interaction.md#how-to-reproduce-the-integration) build the numerical kernel. The full suite runs both automatically.

### Why the original tilted layout fails

For input **10**, the answer should be **1**. In this experiment that means a negative wave. On our finest mesh, both receivers got the wrong sign at both sizes.

| Width | Required | Lower port | Upper port |
|---|---:|---:|---:|
| 1 | −1 | +0.01539 | +0.02662 |
| 1/2 | −1 | +0.00557 | +0.00959 |

We ran 48 row evolutions of the nonlinear harmonic equations, measuring 192 signed projections. We checked the update against an exact curved spacetime, enlarged the box and used an adaptive fine grid. At unit amplitude and width the two mixed responses on the finest grid were about −0.000020 and −0.0000074. The target is +0.5. The large deficit is much clearer than the precise value of a tiny mixed term. See the [all-row results and controls](docs/Collision.md) and [equations](docs/Harmonic.md).

**Can we fix the sign by turning one packet or making the receiver smaller?** Keep the left axis and both detectors along z, the readout at harmonic time 9/4 and the centers fixed. Let e be any fixed unit axis for the right packet. At either port, for every 0 &#60; λ ≤ 1, the first variation obeys

<p align="center"><img src="docs/equations/c69b3d397a4afa2cb85c.png" alt="lim_(ε→0^(+))(p_(10))/(ε)≥(λ^(4))/(25)(1−(e⋅z)^(2))." width="269"></p>

A fixed nonparallel tilt makes the right side positive. The [local energy estimate](docs/Harmonic.md#why-these-seeds-meet-the-regularity-condition) bounds the projection error for this launch family by O(ε<sup>2</sup>λ<sup>4</sup>) uniformly over widths. One sufficiently weak launch regime therefore fails at **every smaller width**, even if the width depends on the amplitude. Parallel axes fail by reflection. There is no numerical cutoff for that regime here. Changing the clock or both axes gives a different question.

The [interval calculation](experiments/localized/all_widths.py) splits the range of widths into two pieces and checks four polynomials. On each piece their values are weighted averages of positive numbers. The [Lean file](formal/Sign.lean) checks the signs of all 106 exported coefficients using integer arithmetic. Run `python3 tools/sign_certificate.py` to compare those inputs with a fresh exact calculation. The derivation of the polynomials is a [written proof](docs/Harmonic.md).

### Can an accelerating chain have finite cost?

For an observer who tests the magnetic part H of the Weyl curvature, halving the width doubles a lower bound on the integral of &#124;H&#124;<sup>2</sup> in space. If each reading must persist for a fixed fraction of the width, halving the time cancels that factor. The [curvature estimate](docs/Scaling.md) gives a cost per restored output that survives compression.

<p align="center"><img src="docs/equations/816266109382e8089799.png" alt="nα_(0)τ_(0)b_(0)a_(0)^(2)≤r∫_(U)&#124;H&#124;^(2)dV_(4)." width="253"></p>

Here n counts individual pulses of amplitude at least a<sub>0</sub>. Their duration is at least τ<sub>0</sub>λ, the lapse stays above α<sub>0</sub> and the detector has a uniform positive calibration b<sub>0</sub>. At most r pulse regions overlap. With a finite right side only finitely many can pass this test. Finite total mass alone does not bound that integral. A singular limit could still have divergent curvature cost. This geometric detector and the coordinate projections in the collision have different assumptions.

### A separate plane-wave experiment

Two plane gravitational waves meet. Each word has eight equal intervals with a prescribed direction in [polarization space](experiments/vacuum/angles.txt). A slot immediately after it is initially quiet. We solve the two-polarization vacuum equations and measure what appears in that slot on the opposite side. The solvers receive the angles, never the desired answer.

At 32-fold compression, one measured slope was within 0.064% of its target +0.03 or −0.03 at the sampled points. The sign was right for all four inputs. The other polarization retained information about the inputs.

**A test that can catch a false positive.** Let c and d vary independently on the next two gates. Count a row only if both children answer correctly. Then remove the short connecting signal while leaving the earlier part of the field alone.

| Receiver | Intact | Signal erased | First component reversed |
|---|---:|---:|---:|
| Same input word at 64-fold compression | 7/16 | 7/16 | 7/16 |
| Different, tuned input word at 32-fold compression | 16/16 | 16/16 | 16/16 |
| Manually isolated receiver with its own settings | 16/16 | 7/16 | 4/16 |

The tuned result survives deletion. The earlier field provides another route for the information. The last row shows that a receiver can be made sensitive to this slot if we manually replace the earlier field and isolate one component. These edits are diagnostic tests. No gravitational mechanism performed them. Equal counts alone do not mean the fields were identical.

### Why speeding up the wave cannot fix this design

Imagine tracing a curve with a pen. You can draw the same curve twice as fast, but that cannot make a short stroke into a long one. Here the curve is the polarization state F = (φ, W) with length

<p align="center"><img src="docs/equations/2922c265b44bd0ad44ef.png" alt="ℓ=∫√((φ^(′))^(2)+e^(−2φ)(W^(′))^(2))dt." width="284"></p>

The input word has length B = 1.28. For any choice of polarization directions at this constant speed, assuming a regular interaction, either quiet slot of width 1/k satisfies

<p align="center"><img src="docs/equations/9f03991af5da756a57c7.png" alt="(ℓ_(slot))/(B)≤(160)/(33k)≤(5)/(33)(k≥32)." width="302"></p>

This ratio measures polarization length. Energy obeys a different law. The [full proof](docs/Transport.md) uses the vacuum equations. Their rotation terms turn the polarization vectors without increasing their lengths. Bounding the remaining terms and integrating from the empty slot gives the inequality. An independent calculation puts the largest attainable ratio after both slots cross near **5.18%** at k = 32.

Taking the entire outgoing wave instead preserves differences between histories at fixed area. Trying to fit two complete copies on both original axes also runs into focusing. Plane waves extend indefinitely sideways. This experiment makes no claim of finite total gravitational energy for those waves.

### Could the record escape in another direction?

We can prescribe finite-energy radiation in disjoint angular regions. Send one copy into a pair of opposite cones, the second into another pair, and the record into the remaining pair. For unit inputs at k = 8 the three allocations are 1/8, 1/8, 7/4. Opposite cones balance momentum.

The [radiation experiment](docs/Radiation.md) checks the budget direction by direction. A second construction checks integrated constraints on the far field. Neither evolves an incoming localized wave into the specified outgoing beams. In particular a single outgoing beam has a different angular shape from the required next input.

There is a catch. This prescription already illuminates the history cones on the way in. Suppose they instead start dark, with an empty strip separating them from the beams. Under [matched vacuum boundary conditions](docs/Angular.md) an exactly dark strip prevents any net transfer into those cones. Allowing some radiation in the strip gives the necessary bound

<p align="center"><img src="docs/equations/7abd8cde52e88c0aeaa7.png" alt="TE_(strip)≥0.0108972E_(history)^(2)." width="262"></p>

Here the duration bound applies to each direction in the strip. At 8× compression with unit strip duration, putting 1.75 units in the history cones requires at least another 0.03337 units in the strip. The budget was already exhausted. Other routes, including history at different times or in previously illuminated directions, remain possible. Run `python3 experiments/radiation/collar.py` to check the constants.

**What would change the answer?** Evolve the full localized data through the first gate and its two children. Show that one fixed geometry routes the record away and gives both children complete, reusable inputs. Change the record at fixed signal and check that neither child is affected. Remove the signal and check that the children lose the necessary information. Account for finite total energy and a specified external detector.

## Energy, focusing and escape

If the jointly generated field is too small, a natural experiment is to bring an independent wave into the collision. The pump must be identical across the four data words. Otherwise a change in the pump could supply the answer. We test the mixed response at the receivers and the geometry through which it must escape.

### What happens when we supply extra energy?

How much of a large detector reading belongs to the interaction? Erase the data waves while leaving the pump in place.

**The extra wave made the field stronger, but it failed to restore the answer.** We ran 75 vacuum evolutions. In one test, the detector read about −0.00434. We erased both input waves. It still read −0.00434.

So we asked a harder question. If we could measure any linear combination of the field across the whole receiver, how large an answer could we get while making 00, 01 and 10 look identical? We allowed an offset and a measurement vector of norm at most one. The [derivation](docs/Pump.md#what-counts-as-amplification) gives the exact optimum for these four fields.

| Finest grid, unit width | Without pump | With central R pump |
|---|---:|---:|
| Estimated initial ADM mass | 6.24 × 10⁻⁸ | 1.56 × 10⁻⁴ |
| Best equalized scalar amplitude as a fraction of launch | 0.000006393 | 0.000006392 |
| Worst relative error against a fresh first input | 1.022 | 7.268 |

Even the optimized measurement would need about **156,000 times more amplitude**. The tiny difference between the two scalar results is below the precision we can defend. This rules out the tested design at the sampled parameters. It leaves more strongly nonlinear interactions open.

We found differences between the three histories on two outer spheres. Those differences also persisted inside the receivers. We have no demonstration that gravity can isolate the record in escaping radiation.

A separate [reversible mode model](examples/pumped.py) takes a fresh auxiliary at each gate and returns two restored amplitudes. For real input errors up to 10% and pump errors up to 1%, the [sharp worst-case error](docs/PumpedSDK.md#sharp-error-for-the-real-gate) is 3.74668% rounded up. A simpler estimate gives 6.4%. All 64 noisy depth-ten trees passed. The interaction that moves the power is built into this model. Deriving it from vacuum gravity remains the challenge.

~~~bash
python3 -m examples.pumped
python3 tools/pump_audit.py
~~~

[Full method and reproduction](docs/Pump.md) · [Numerical results](results/pump_summary.txt) · [Lean checks](formal/Pump.lean)

### Can two delayed pulses restore the outputs?

**None of 28 pump settings produced two reusable waves.** We moved the auxiliary energy into two separated pulses, reversed their signs independently and tested all four data words. The [128 evolutions and controls](docs/Delayed.md) show why it matters to measure the whole output. On the finest grid with all 16 sign combinations, the projection of the two-bit interaction onto the intended waveform rose by 31–46%. The norm of the interaction itself fell by about 1%. The best projection there was 1.47 × 10⁻⁸ against a target of 0.5.

![Central pulse calibration and the signed projection at both receivers](docs/delay.svg)

A fixed linear correction with a common offset would need [gain above 300,000](docs/TimingSDK.md#what-would-a-downstream-linear-amplifier-have-to-do) on these sampled fields. The [independent equation checks](docs/EquationsAudit.md) and an exact flat-wave calculation separate two sources of error. The weak evolution agrees closely with the discrete prediction, yet that prediction misses the exact central amplitude by nearly 20% at this resolution. A finer test must establish convergence before the measured changes can be attributed to gravity. The [research connections](docs/Connections.md) explain why focusing, transfer into the right waveform and switching another gate need separate tests.

### Does gravitational focusing help the gate?

The [vacuum experiment](docs/Pilot.md) measures two effects separately. First, we follow the inward and outward motion of light around an intense pump. Then, in runs that reach the receivers, we measure how much of the field has the correct shape and sign to drive a child. The [experiment goal and stopping rules](docs/Critical.md#experiment-goal) require both properties to be tested at a shared setting before claiming a working device.

![Isolated sphere and receiver measurements](docs/critical.svg)

At strength 10, the signed mixed projection at half width rose from 1.006 × 10⁻⁸ to 4.497 × 10⁻⁸ on the finest receiver grid. A clean child needs 0.5. The increase survived a smaller time step and a farther boundary. Halving the launch reduced the absolute interaction increment by about four. The full relative error rose from 1.007 to 36.342 at the nominal amplitude. Even the [best possible common subtraction](docs/Pilot.md#could-perfect-removal-of-the-pump-fix-the-error) leaves an error above 100%.

At strength 2,500, both future light expansions were negative everywhere we sampled on a sphere, with or without the data waves. This warns against using the setting. We lack a resolved dispersal endpoint, so this measurement cannot locate the collapse threshold.

### Does the pump focus before the data arrive?

**At strength 2,500 the pump appears to focus too early.** In the [adaptive study](docs/Adaptive.md) an [independent search](docs/Horizon.md) found a distorted marginal surface candidate by time 0.0625 on four grids. A slightly smaller surface had negative inward and outward expansions in every sampled direction. The same warning appeared with both inputs removed. At that time the fixed sphere alone still missed it.

![Fitted radius range and closest sampled ray at 32 cells per unit](docs/adaptive.svg)

At time 0.0625 the candidate extended to radius 0.425, while the nearest of the [34 tracked rays](docs/Rays.md) was still at radius 0.481. The first ray crossed the separate radius 0.375 sphere around time 0.427. Each bar shows sampled radii on a fitted surface. A crossing of curves in this plot cannot identify a shared event. The [travel calculation](docs/CausalSDK.md) explains what additional bounds would rule out influence from either input.

We exclude this launch from the search for a regular gate. A local numerical surface cannot establish an event horizon, a collapse threshold or the earliest causal path. The [data and checks](docs/Adaptive.md#reproduce) include early stops and failed searches.

### Can a pump close to collapse do the job?

A small signal might determine the fate of a large pulse. There are two ways this could mislead us. A small error in the pump can imitate a bit, and an excessively strong pump can start with the outward light rays already converging.

* **Test the output shape.** None of the [36 two-port comparisons](docs/Diagnostics.md) from the pump experiment came close to the required signed interaction in the direction of a fresh child pulse.
* **Check the starting geometry.** In [55 isolated-pump constraint solves](docs/StrongPump.md) across five grids, the estimated outward expansion bound is negative at strength 30,000. Accounting for the angular distribution also rules out 10,000 under the same numerical criterion. This is a conservative reason to exclude that launch. The two future expansions have opposite signs on this sphere. We have not located the collapse threshold.
* **Measure a usable range.** The [research protocol](docs/Critical.md) requires regular dispersal, both receivers, radiation carrying separate history, and two actual downstream gates at the same setting. If the entire response depends on just one additive control, a pump error as large as one bit’s contribution can make 01 and 11 identical regardless of gain.

### What can we rule out for gravity?

* **Polarization tolerance.** With opposite auxiliary phases, a [reflection argument](docs/VacuumLimits.md) gives an exact obstruction for any reflection-equivariant gate accepting specified shape changes below 0.29%. The proof allows strong nonlinear dynamics.
* **Tuning near collapse.** A [conditional limit](docs/JitterLimit.md) rules out arbitrary weakening of the bits under fixed fractional pump jitter and explicit regularity or failure hypotheses. A finite-amplitude asymmetric design is still open.
* **Single-port recovery.** The [receiver bound](docs/Separation.md) tests any deterministic readout on the measured tensor at one port. In the [field measurements](docs/PortModes.md) a worst-case additive error radius of 3.2% of a fresh template makes opposite answers indistinguishable. Six [higher-resolution evolutions](docs/PortModes.md#two-opposite-answers-under-refinement) tested one pair requiring opposite signs. At 20.7 million cells, the two waveforms remained only 0.061 template units apart at either receiver. The 3.2% budget is hypothetical and independent of launch tolerances.
* **Using both ports together.** Two fixed linear filters recover the ordinary data amplitudes well enough to run the optical gate in simulation. Removing the measured nonlinear two-bit contribution leaves all 480 test forks successful. The optical stage supplies the useful nonlinear computation.

## From a local product to two paths

A resonance is a way for many small contributions to add with the same phase. The sums of the incident and outgoing frequencies have to match, as do the vector momenta. Even then the polarization can make the coefficient vanish. The [tensor calculation](docs/Resonance.md) and [polarization test](docs/Helicity.md) ask which local products the vacuum equations actually give. The spectral experiments ask what circuits those products could support if the fields reached the right destinations.

### Why use peaks in a spectrum?

OpenAI's [*Vacuum gravitational collapse I*][source] asks whether gravity can produce a singularity that a distant observer can see. The authors report a construction using incoming gravitational radiation in vacuum. Inside it, groups of narrow spectral peaks carry bits. A fixed program helps regenerate those peaks as the collapse proceeds.

One piece of their [restoration rule][restore] is easy to try on a calculator.

<p align="center"><img src="docs/equations/432e4e9fe0b68f3a7766.png" alt="ϕ(z)=(4&#124;z&#124;^(4)−&#124;z&#124;^(16))/(3)." width="202"></p>

At zero and one the output equals the input and the slope vanishes. Small amplitude errors therefore shrink to second order. Silence stays silent. To represent a logical zero that may need to trigger an output, the [occupied reference construction](docs/Occupation.md) supplies an additional pulse. Its cost belongs in the energy account.

### Can four gravitational waves drive a second interaction?

[Explore the polarization fixed point](examples/polarization.html) · [Derivation and proof](docs/Helicity.md) · [Reproduce the experiment](docs/RelayTest.md)

**The vacuum equations give the required local product. Getting the right waves to the next gate remains open.** We derived a [four-wave coefficient](docs/Resonance.md) directly from the vacuum equations in a flat frame. A second calculation using the full curvature tensor checks it independently. At one crossing, a particular [elliptic polarization](docs/Helicity.md) reproduces itself. After removing a common factor, the two positive-frequency amplitudes multiply the conjugates of the other two.

| Test | Result |
|---|---|
| [Spectral fork](docs/RelayTest.md) | All 4,096 three-site patterns passed with two live children. Worst sampled field error below 0.0751% of a unit peak with the specified disturbances. |
| [Whole frequency line](docs/Relay.md) | In the normalized model, 0.000002 component error on each input arm returns below 0.0000014 on every receiving arm. This allows reuse with a fresh reference. |
| [Stationary paths](docs/Carrier.md) | At this crossing, an output at frequency ω needs input centers 4ω/3 and 5ω/6. A finite set cannot feed itself on a common clock with frequency-preserving paths. |
| [Time-dependent paths](docs/Conversion.md) | Two pulse settings deliver the required frequencies for four prepared inputs. Focusing increases the field by 12.47%. A conserved momentum prevents direct propagation from the aligned output into a receiving slot. |
| [Amplification](docs/Bridge.md) | Even the explicit inequalities in the manuscript's scale hierarchy demand more than 7.31 × 10²⁶ S private bridges per terminal, where S is its scale parameter. This cost is construction-specific. |

The [seven-interaction circuit](docs/Arms.md) assumes the needed gains, carrier changes and matched frames. It applies the principal lens convolution and passes the resulting fields directly to two children with independent operands. The finite simulation uses smaller parameters than the sufficient analytic bound. The physical test still needs finite packets, causal delivery, energy accounting and a separately measurable history signal.

[Interactive relay lab](examples/relay_lab.html) · [Run the spectral experiment](docs/RelayTest.md#reproduce) · [Two-component SDK](gravity_computer/vertex.py) · [Raw scores](results/two_modes.txt) · [GPU comparison](results/relay_gpu.txt) · [Paper, sections 76–82](paper/GravityComputer.pdf)

### What does the collapse construction supply?

The [source comparison](docs/Sources.md) follows the December 31 collection from its spectral rules to the assumptions on the surrounding spacetime. The distinction between a scheduled calculation and a reusable device also applies to Newtonian dynamics.

* **Can an internal spectral rule compute NAND?** Yes, in the [ideal spectral network](docs/Relay.md). Vacuum I requires a rule that preserves silence. A separate occupied reference track lets the [occupation code](docs/Occupation.md) meet that condition. With 4% data error and 0.1% reference error the sharp output error is below 2.596%. The two tracks still need physical routing and amplification.
* **Can our measured gravitational fields drive two more gates?** No in the tested configuration. On the finest grid even a joint processor that never increases distances has a [sharp worst error of 96.95%](docs/PairVerdict.md) for two opposite answers. The bound is specific to these observations and gain condition. Other gravitational architectures remain open.
* **Could three Newtonian bodies give two readings?** Under the [symplectic approximation theorem](docs/NewtonianReadout.md), a single common return iterate can put both signed answers within 3% of target in an adapted chart. Three of the four words leave the input region. The map cannot be iterated as the same gate without further preparation.

### Why the direction of the wave matters

One resonant crossing returns a wave of frequency ω from inputs at 4ω/3 and 5ω/6. Starting with 600 Hz would require two 800 Hz and two 500 Hz inputs. A [time-dependent converter](docs/Conversion.md) gives the right central frequencies and at least 12.47% focusing gain for four prepared probes. A symmetry preserves a component of momentum along a null direction. The actual output has the wrong value to supply any input directly. [Change the burst length](examples/conversion_lab.html) to see why a frequency at a single event also misses the timing problem.

[Changing axes](docs/Reversal.md) can match one high-frequency input. A second argument follows the whole field through the changes of direction. When each stage is linear, preserves positive wave action on complete matching surfaces and has the same pump preparation for both words, the norm of the difference between the two fields is conserved. Two disjoint equal outputs can each receive at most 1/√2 of that difference. The [action bound](docs/Action.md) leaves open nonlinear and conjugating interactions. [Change the angle](examples/axis_lab.html).

### Can a shared pump keep both outputs in range?

A second arrangement keeps the carrier frequency fixed. Denote the signal by D and the pumps by S, H₁ and H₂. The two desired momentum matches S+H₁ = D+R₁ and S+H₂ = D+R₂ imply H₁+R₂ = H₂+R₁. The receivers can therefore exchange energy. Exact [polarization contractions](docs/Exchange.md) quantify that interaction. In the reduced Hamiltonian, neglecting exchange can make two very different output levels look equal.

At unequal pump strengths, depletion brings both magnitudes back near 0.68. Now add a test law in which each mode's frequency shift grows with its action. The six rates enter the magnitudes through just two mismatches. Without correction, conservation of energy rules out simultaneous recovery at any duration for shift coefficient magnitude at least 0.38. At coefficient one, two fixed offsets put both output magnitudes back in [0.646, 0.714] throughout the seed interval. The [integer bounds](results/detuning_bounds.txt) apply at the stated interaction duration. A phase perturbation still passes through with unit magnitude.

[Try the fixed offsets](examples/stability.html). A separate [timing control](docs/Detuning.md) keeps all three integrated interactions equal. Moving the two pulses in opposite directions by 5% of the duration pushes one output outside the band. The prescribed diagonal law, finite overlaps and physical routes must all be derived for the same spacetime before treating this as a design for a gravitational amplifier.

A wave leaving the parent already has a direction. Turn the entire child until its data port faces that wave. The remaining freedom to roll the receiver about the ray changes the phase by twice that roll. [Following the two actual complex amplitudes](docs/Handoff.md) gives child inputs 0.67900260 and 0.67971446 from a seed of 0.68 in a lossless link model. A sufficient transmission of 0.99 makes collection demanding. At 900 Hz, even the three-cell example requires a radius above 131,000 km under its chosen spectral cap. A [second layout](results/handoff.txt) avoids extra central resonances for 31 cells. Its smallest nonzero squared defect is only about 2.1 × 10⁻⁷. The next question is which of these nearly matched rays overlap in spacetime.

Consider the most crowded case for the two-child geometry. Allow a packet on every one of the 16 directions. A [spatial and temporal integral](docs/PacketLink.md) can distinguish the two wanted waves even when the other packets have arbitrary phases. The nominal overlap magnitude is 0.999820. A longer flight gives 0.233596. The [continuous bound](results/packet_link.txt) leaves both measured magnitudes in [0.649, 0.711] at the nominal length under the prescribed packet and norm assumptions. [Move the clock](examples/window.html) to see how easily a good magnitude can hide a phase error. The calculation assumes ideal coherent measurement. A real nonlinear child has to select the incident mode through its own coupling.

### What if the pump itself selects the signal?

Let the input cross two Gaussian pump waves. In [weak cubic transport](docs/Shape.md) the overlap along an outgoing ray selects a Gaussian average in one direction and attenuates the other two. The answer is a field that can enter the next crossing directly. A repeated fixed turn has no nonzero square-integrable profile that reproduces up to nonzero scale. One axis always gets squeezed.

[Alternate the rolls](examples/shape.html) and a round input stays wider than 1/√17 pump radii on every branch. The exact three-turn determinant is at least 22528/40625 in magnitude. That keeps every direction accessible to the line averages. It does not supply energy. For either schedule even the best incident shape retains at most 0.789910 of its norm per two selections before multiplying by the pump coupling. The [numerical and rational checks](results/pump_shape.txt) separate this geometric loss from the much larger loss at weak strain. These pulses and the disk measurement use different envelopes.

### How strongly can the children load the parent?

A link is both a parent output and an input to a pumped receiver. In the [coupled calculation](docs/Budget.md) the same wave appears in both equations. Nine pumps and the original seed supply sixteen traveling fields. The child pumps can transfer energy back into each link. At a dimensionless drive of 0.03 the first link norm increases from 0.052615 to 0.052823 under load. [Disconnect the child pumps](examples/budget.html) and both children go dark.

The [exact geometry](results/budget.txt) also gives an obstruction. For half-angle tangents −1 and −5/3 and strength μ ≤ 1/280, the terminal norm is at most 252/650183 of the initial data norm, even with arbitrary real diagonal phase shifts. This controls all regular solutions of the selected transport equations with the stated entrance bounds. The grid calculation independently tests Gaussian pulses. A straight ray never spreads. How much of this conclusion survives when each beam can diffract?

### Can a bright output still lose the message?

Send two different inputs with exactly the same pumps. The [causal wave calculation](docs/Diffraction.md) bounds the difference between the two outgoing fields. For local cubic sources with bounded coefficients and weak incident waves the first link retains at most 7/17 of the initial difference. Each of four terminals retains at most 14/51. Even across a full binary generation the joint bound falls below 0.014252 after 64 steps. [Vary the depth](examples/diffraction.html) to see why the number of branches cannot make up for this loss.

The [two-sign simulation](results/diffraction.txt) follows both children and recovers four nonzero terminal ratios between 5.9507 and 6.6007 in units of 10⁻⁹. This model freezes the coupling. Keeping the momentum dependence in the vacuum Einstein equations gives a separate bound below 2.526 × 10⁻³⁶ for one signed cubic term in the specified 900 Hz example. A second crossing also receives the field that is still being driven. Using only free radiation can miss a contribution of comparable size.

### What if the receiver overlaps the parent pulse?

In the [two-crossing estimate](docs/Crossings.md), two fixed rotations specify the receiving beams. Six pumps fund the two stages together. The retarded field includes both the part on the null cone and the principal value. Splitting time into early and late regions lets us quantify both terms for arbitrary delays. The [integer calculation](results/two_crossings.txt) gives a coefficient 0.369234493875 at radius 0.001. At 900 Hz and 2.862 × 10¹⁹ J total pump energy the smaller fifth-order gain is below 2.357 × 10⁻⁶³. Reaching unity in these terms requires at least 5.895 × 10⁵⁰ J. The inequality leaves higher orders and geometries where the crossing angle shrinks with bandwidth open.

### Will a finite packet reach both children?

A plane wave fills an infinite transverse area. Cutting it down to a finite beam introduces a spread of directions and changes which products add coherently. The following calculations keep track of which bands arrive, what power they carry and how they fall with separation.

In the [finite-packet calculation](docs/FinitePackets.md), four incoming waves produce a field shared by two receivers. Three fresh packets at each receiver supply the other momenta. The signed seventh-order coefficient in each of two disjoint output bands is nonzero at large delay. Its strength falls as inverse distance. [Change the pump geometry](examples/radiation_lab.html) to see where unwanted resonances enter. A separate norm estimate proves a large loss in the narrow, weak four-input channel. These results establish neither restoration nor two live NANDs.

A [uniform energy estimate](docs/EnergyBounds.md) covers arbitrary spectra within two specified sets of seven input bands at every delay. The seventh power of spectral radius is sharp even for well separated packet centers. [Change the frequency and budget](examples/energy.html) to see what this implies for simultaneous transmission. The [Gaussian calculation](results/delay.txt) distinguishes the onset of delayed response from diffraction.

The [cubic vacuum calculation](docs/Cubic.md) carries a shared field to two spacelike separated receiver centers. [Explore the delay](examples/cubic.html) and compare the [uniform amplitude bound](docs/CubicBound.md) with the explicit compact spectra. [Three electronic mixers](docs/Mixer.md) can test a failure of phase-based readout. This bench experiment uses electrical supplies.

The [near-forward calculation](docs/Forward.md) keeps the principal value and regular pieces of the retarded field together. The [finite-delay data](results/retarded.txt) separate a forward response from residual overlap. These estimates concern selected perturbative terms. They do not bound every term in a nonlinear spacetime.

### What if the pump overlaps itself?

Measure the energy of the entire probe and separately collect radiation in two disjoint patches across a great circle from the incident probe. The [forward energy argument](docs/Transfer.md) reverses all four legs of the Einstein interaction. That cancels the action interference and leaves a small frequency difference in the energy. The [exact unequal-frequency example](results/transfer.txt) shows why the lab energy term can survive. At 900 Hz, radius 0.002 and pump energy 2.862 × 10¹⁹ J the interference is below 1.447 × 10⁻³⁴ of probe energy. The smaller cubic gain in the two patches is below 3.995 × 10⁻²⁹. [Change the radius](examples/line.html) to see which bound improves. If the bit modulates both beams, count both in the same energy budget. The [weaker output difference](docs/Transfer.md#could-a-weak-signal-steer-a-stronger-probe) is below 4.613 × 10⁻²⁹ times the joint input difference in the selected channel. The full field at zero momentum transfer still needs a treatment of its long-range phase.

### Can the parent steer a probe that is already there?

For smooth spectra the [singular part](docs/Bright.md) of forward cubic radiation is an infinitesimal translation set by the pump energy and momentum. Move the pump without changing these moments and the difference has a finite limit. Both receivers can overlap the probe. For a 30,000 km displacement at 900 Hz, fractional radius 0.002 and 1.431 × 10¹⁹ J per beam the weaker change is below 1.248 × 10⁻²⁸ of the change in the pump. A [rational series](results/bright.txt) brackets one angular response between 3.350900294161 and 3.350900294162. This calculation fixes the probe and reference frame. Other nonlinear channels and the physical source of the displacement remain open.

A [receiver with finite memory](docs/Passband.md) averages complex amplitudes and integrates the outgoing flux over the entire record. At fixed total four-momentum a frequency threshold cuts a sphere along a circle. Bounding transfer across that circle controls any spectral weight of bounded variation. The squared sinc has total variation e²−5 on the real line. In the same beam budget the cubic interference is below 1.367 × 10⁻³¹ of incident probe energy for one second of averaging and below 6.721 × 10⁻²⁹ for any duration. A fixed-clock coherent projection can retain the common phase. The [numerical checks](results/passband.txt) test the angular kernel, sidelobes and time-domain filtering separately.

A short exposure depends on both endpoints. The [arrival calculation](docs/Arrival.md) uses four earlier pulses in the probe to adjust them. An affine delay on the sphere has four coefficients. Inside a one-milliradian field the predicted shift amplifies bounded timing errors by less than 1.671 even though fitting all coefficients is poorly conditioned. In the translated pump example, reserving half the incident energy for these pilots gives a first-order differential reading below 3.661 × 10⁻²⁹ of the total probe energy. The estimate presumes the triggers reach the receiver in time.

A [flat aperture](docs/Collector.md) can intercept only part of a narrow pilot. Write s for aperture radius times transverse wave-number radius. For arbitrary scalar profiles on a disk the optimal half-energy threshold lies between 1.6678729536 and 1.6678729537. A positive polynomial bounds the radial operator and the remaining angular sectors share too little squared norm to beat it. For a 0.1 milliradian pilot and frequencies up to 900.9 Hz the necessary radius exceeds 883,338.61 km. A clock could use a smaller fraction. Its timing accuracy and separation from other pilots need a receiver model.

A small intercepted fraction can still carry timing information. For [four coherent pilots](docs/Array.md) of known shape at 900 Hz, a 79,602 km disk radius gives 74.4% amplitude leakage between a central and a ring channel if measured separately. Joint fitting on the disk has amplitude error gain at most 85.79065902. Accounting for the delay variation across each patch gives a conservative limit of 136.86854445 for the affine fit. [Independent quadrature](results/array.txt) gives 82.72 for that fit. At one frequency, a bounded linear reading that rejects every possible illumination of an open patch rejects the entire field. Knowledge of the pilots matters. Causal estimation and detector noise remain open.

## Reading the field with matter

If the gravitational output is too weak to drive a second vacuum interaction, could it steer a powered receiver? Send light down two paths, let the gravitational field change their relative travel time, then interfere them. A [three-path model](docs/PhaseReadout.md) uses specified null matter to separate the input counts. [Vary the input levels](examples/phase.html) and inspect the [path data](results/paths.txt). Real mirrors, sources and clocks move too.

### What changes when the source and receiver can move?

A conserved emitter sends two opposite pulses. A freely falling clock cancels the logarithmic part of the incoming ray delay. Fold the paths with three falling mirrors and the mirror motion produces a measurable phase in linear geometric optics. One supplied optical probe then gives two NAND power readings with a fixed phase trim. The relative phase records whether zero or one control was active.

**Power is still missing.** At 1064 nm this geometry needs 2.58 × 10³⁶ J per active control. Two children powered solely by the probe would need at least twice that between them, even with perfect conversion. No autonomous trigger is established.

[Try the timing and phase controls](examples/emission.html) · [Read the finite-source analysis](docs/Emission.md) · [Build the voltage test](docs/Emission.md#smallest-bench-test) · [Check the data](results/emission.txt)

### Where does the disturbance go?

The [absorbers recoil](docs/Recoil.md). A receiver quiet at pulse arrival can move too far by readout. Two perpendicular arms cannot average away a fourfold angular error. In a [free-arm calculation](docs/Radar.md) eight precisely weighted directions suffice for the specified disturbance. A [twelvefold source](docs/Bundle.md) suppresses motion of individual arms under strict symmetry assumptions. A [finite elastic support](docs/Bar.md) can even reverse the light-pressure response after ten microseconds. The input to a material switch must be evaluated at its actual read time.

### Can a short signal operate a slow gate?

**In a powered optomechanical model, yes.** A short light pulse pushes a mirror. A timed cavity pulse reads the motion near its peak. The output drives two children, which drive four more gates. A bound on drift, force imbalance and residual motion gives a reusable operating interval without measuring the bit between stages.

A proposed gravity input uses three finite Gaussian beams and a moving-mirror phase screen. It needs an extraordinary source and exposes the children to unwanted tidal motion. One radial placement fails. The output signals are optical and the pumps are external.

[Explore the clock timing](examples/impulse.html) · [Read the derivation and bench test](docs/Impulse.md) · [Check finite apertures](results/aperture_check.txt) · [Inspect the pulse data](results/impulse.txt)

### Where does the restoration curve occur naturally?

A nonrotating black hole gives the exact curve **2f/(1+f²)** in a relative phase of gravitational waves. Here f is scaled frequency. For equal in-phase incident parity pairs, getting at least 95% of the maximum quadrature returns less than 0.15% of the incident energy, even for a broad packet.

A powered optical cavity gives the same curve with mechanical detuning as its argument. Two stages send continuous signals to two child gates in a reduced optomechanical model. The example fails a room-temperature noise check. Connecting it to a gravitational signal remains open.

[Compare physical options](docs/Resonator.md) · [Prove the return bound](docs/Parity.md) · [Try both experiments](examples/resonator.html) · [Inspect the radial data](results/parity_scatter.txt)

### Can we correct amplitude without introducing ringing?

A two-multiplier electrical model reduces a 10% amplitude error to less than 0.56% in 500 µs with a held drive, explicit reset and a bounded feedback delay. Equal time constants allow overshoot. A separate contraction estimate controls internal perturbations. The vacuum calculation has no demonstrated equivalent.

[Try the switching controls](examples/settling.html) · [Read the stability proof](docs/Settling.md) · [Check the simulated responses](results/settling.txt)

### Can the waves themselves drive a circuit?

**Yes for an ideal optical interaction. The tested gravitational channel fails.** Three sections of a material with a quadratic response can take two signed fields and a reference, draw power from fresh harmonic waves and emit two exact copies of the NAND answer. In the [three-stage design](docs/ExactSwitch.md) the derivatives with respect to both complex inputs vanish at all four clean words. The two children carry the signal directly into their next gates. Residual harmonics and unused coupler ports keep the information needed to reverse the ideal calculation.

![Optical transfer through three sections and waveform errors for two designs](docs/switch.svg)

The [real analysis proof](docs/Proof.md) verifies the nominal optical trajectories and quadratic error suppression in Lean. A [separate integer enclosure](docs/IndependentBounds.md) allows simultaneous 10% real and 1% imaginary data errors plus specified reference, pump, length and junction errors. It bounds each complex child error below **2.0%** for the three-stage design and **2.4%** for two stages. A [common phase rotation](docs/PhaseControl.md) still rotates both children.

With mild propagation effects, two independent simulations of the [four-bit adder](docs/WaveArithmetic.md) passed every wire on **256 of 256** ordered input pairs. In the ideal time-local order-64 model, an [interval lower bound](docs/AdderCheck.md) proves eight gate-78 failures that final output checks miss. A stronger disturbance setting passed all 16 forks and failed a one-bit adder. These are distinct tests. No device has been fabricated.

[Explore a switch](examples/wave_lab.html) · [Run the SDK](#run-the-research-sdk) · [Which wires fail?](docs/Edges.md) · [Experimental context](docs/ParametricSources.md) · [Reproduce](docs/Reproduction.md)

### A gate that corrects phase errors

[OpenAI’s fifth vacuum paper](docs/Sources.md) shows how several precisely timed interactions can cancel first-order errors around one state. A signed bit has two states. We found a combination of three cubic interactions whose first derivatives vanish at **both +1 and −1**, for amplitude and phase errors alike.

    S(z) = z + conjugate(z)/2 − |z|² z/2

In the [complex gate model](docs/Coherent.md) every term in the NAND drive and the correction has its own gain and phase error. With 10% input errors, a 0.75% complex coefficient error budget keeps every output inside the input range. At 0.76% we give an explicit counterexample. This specifies how accurately a physical device would need to combine these paths. The model assumes that the paths and their power are available.

## From a physical gate to a program

The physical tests separate a local response from a reusable signal. We can now ask what a programmer could do if the specified transfer, references, history channels and energy supply were available. The SDK keeps ideal gate and field calculations separate so that a successful program cannot silently supply a missing physical interaction.

### Try the programmable circuit

From the repository root, use Python 3.10 or later. These commands need only the standard library.

```bash
python3 -m examples.add 5 3
python3 -m examples.cascade
python3 -m examples.half_adder
python3 -m examples.scaling
```

The first program computes `101 + 011 = 1000`. It uses 53 NAND gates and charges for 42 input pulses, including repeated launches. The next program tries all 16 ways to supply a gate and its two children. Each child receives the actual pair of amplitudes from its parent. The simulator never reads a bit to reconstruct an internal wire.

```python
from gravity_computer import cascade, encode, nand

a = encode(0, gain=0.93, leak=-0.02)
b = encode(1)
root = nand(a, b, k=8)
print(root.left.read(), root.right.read())   # 1 1
print(root.reverse())                       # recover both signed input pairs

run = cascade(a, b, encode(1), encode(0), k=8)
print(run.read("left"), run.read("right"))   # 0 1
print(run.audit())                          # 2.1153 in, 2.0528 history, 0.0625 out
assert run.recover()["a"].close_to(a)
```

The four inputs are 0, 1, 1, 0. We have deliberately weakened the first pulse and let a small signed amplitude leak into its other rail. Both children receive 1. The left child also gets 1, so its answer is 0. The right child also gets 0, so its answer is 1. The children each have a spare output. The energy total includes both.

### Run the research SDK

Start with the [installed package](SDK.md). Twenty-two calculations work from Python or a terminal. In the [example record](results/sdk.txt), 5 + 3 produces 1000 in binary. The reversible trace contains 53 gates and recovers 42 launched pulses. The optical control gives a target of 7.821 when limited too early. The prescribed packet has overlap magnitude 0.999820, falling to 0.233596 over a longer flight. After 64 selections on arm one the minimum width is 0.088045 with fixed rolls and 0.343393 with alternating rolls. Use the budget command for a bound on both loaded children and the sample command to vary the measurement timing. The tree command bounds signal separation and shutter reports illumination mismatch. Use crossings to divide one energy budget across six pumps and read to check a moving mirror against the latch threshold. Use line for the cost of a sequence of additions and forward for energy flow into a probe. Use dither to calibrate a turning support and bright to move the pump relative to an illuminated receiver. Try leveling for a weight error and passband for energy crossing a spectral edge. Only the addition executes an arithmetic circuit.

Use Python 3.10 or later. The following examples run from this checkout with the standard library. Install the package for other projects with `python3 -m pip install .`. For the spectral relay, install NumPy as well with `python3 -m pip install '.[relay]'`.

~~~bash
python3 -m examples.parametric
python3 -m examples.pumped
python3 -m examples.coherent
python3 -m examples.screen
~~~

| API | What you can test |
|---|---|
| [gravity_computer](SDK.md) | Audit an integer sum, exchange detector paths or measure a finite wave in SI units |
| [gravity_computer.relay](docs/RelayTest.md) | Integrate a normal mask and propagate sampled spectra to two children using NumPy |
| [gravity_computer.vertex](docs/Resonance.md) | Apply the normalized two-helicity tensor to four complex incident fields |
| [gravity_computer.arms](docs/Arms.md) | Compile a NAND step and test per-path amplitude and phase errors |
| [gravity_computer.bridge](docs/Bridge.md) | Schedule amplification and count the private bridges needed at each terminal |
| [gravity_computer.occupation](docs/Occupation.md) | Restore two scalar occupation tracks and compute the sharp input-error bound |
| [gravity_computer.thermal](docs/Thermal.md) | Form the inertia matrix, propagate thermal covariance and bound crossings throughout a word |
| [gravity_computer.yaw](docs/Yaw.md) | Exercise the powered fork with a reacting frame and a local reference |
| [gravity_computer.carry](docs/Carry.md) | Recover both operands and the incoming carry from the wheel record |
| [gravity_computer.detuning](docs/Detuning.md) | Compare full and rotating coordinates with frequency shifts and finite pulses |
| [gravity_computer.handoff](docs/Handoff.md) | Rotate full cells, follow the complex data and evaluate [finite photodiodes](docs/Readout.md) |
| [gravity_computer.packet_link](docs/PacketLink.md) | Project a finite TT pulse in space or spectrum and drive the conditional children |
| [gravity_computer.shape](docs/Shape.md) | Propagate centered Gaussian precision matrices and calculate the two-selection norm |
| [gravity_computer.budget](docs/Budget.md) | Bound a loaded sixteen-wave system from an energy and bandwidth limit, or evolve Gaussian pulses |
| [gravity_computer.diffraction](docs/Diffraction.md) | Bound the separation of two symbols at arbitrary distance and simulate the loaded wave equation |
| [gravity_computer.retarded_budget](docs/Crossings.md) | Bound two fifth-order output bands including the driven intermediate field |
| [gravity_computer.transfer](docs/Transfer.md) | Separate total probe energy and deflection into two angular patches |
| [gravity_computer.line](docs/Line.md) | Count stations, exposures, hours and thermal and photon allowances |
| [gravity_computer.dither](docs/Mounts.md) | Predict leakage between coupled mounts and compare with the numerical bath in gravity_computer.mounts |
| [gravity_computer.bright](docs/Bright.md) | Bound the field change for a spatial displacement of the pump |
| [gravity_computer.leveling](docs/Leveling.md) | Reserve torque for independent static installation errors and the ballast |
| [gravity_computer.passband](docs/Passband.md) | Compare two bounds on cubic energy interference after a moving average |
| [gravity_computer.suspension](docs/Suspension.md) | Find two transverse modes and predict the response to a shaking clamp |
| [gravity_computer.pilot_clock](docs/Arrival.md) | Combine four angular trigger readings and propagate timing errors |
| [gravity_computer.spot](docs/Moving.md) | Follow a reflected ray from a translating and rocking mirror |
| [gravity_computer.collector](docs/Collector.md) | Bound the fraction of a pilot accessible on a flat disk |
| [gravity_computer.head](docs/Head.md) | Weigh a mirror and predict torque from neighboring brackets |
| [gravity_computer.pilot_array](docs/Array.md) | Bound field error in four overlapping timing channels |
| [gravity_computer.sampling](docs/Sampling.md) | Test paired exposures, [arbitrary flicker](docs/Shutter.md) and the [powered read](docs/Speed.md) |
| [gravity_computer.handoff.cross_drive](docs/CrossRead.md) | Compare four simultaneous diode currents under independent illumination and gain errors |
| [gravity_computer.beam_swap](docs/BeamSwap.md) | Compare two mirrors through alternating detector paths |
| [gravity_computer.exchange](docs/Exchange.md) | Track all six wave amplitudes, including pump depletion and exchange |
| [gravity_computer.newtonian](docs/NewtonianReadout.md) | Evaluate, invert and decode four symplectic targets with rational coordinates |
| [gravity_computer.parametric](docs/Parametric.md) | Propagate coherent envelopes, recover unused modes, and route an adder |
| [gravity_computer.separation](docs/Separation.md) | Test the sharp noise radius, nonlinear gain and affine limits of a measured port |
| [gravity_computer.pumped](docs/PumpedSDK.md) | Reverse a real-amplitude tree and audit every supply and record |
| [gravity_computer.coherent](docs/Coherent.md) | Perturb complex coefficients separately at two ports and compute worst-case error |
| [gravity_computer.timing](docs/TimingSDK.md) | Compute four-pulse arrival bounds and separate sign contributions with exact arithmetic |
| [gravity_computer.causal](docs/CausalSDK.md) | Bound earliest possible entry and overlap with uncertain directional speeds |
| [gravity_computer.critical](docs/CriticalSDK.md) | Compare matched pump runs and find a shared nominal interval under pump uncertainty |
| [gravity_computer.diagnostics](docs/Diagnostics.md) | Supply four measured waveforms per port and a fixed child template |
| [gravity_computer.Circuit](examples/README.md) | Compile arithmetic on dual rails and account for the input pulses |

## Reproduce the research checks

Use Python 3.10 or newer with NumPy and SciPy, a C++17 compiler, Bash and Lean 4.34.1. The four basic circuit examples need no compiler. The complete Python test suite also imports NumPy and SciPy. The full check uses temporary build files. It needs no external datasets.

```bash
python3 -m pip install -r requirements.txt
bash tools/check.sh
# Optional parallel integration with a CUDA compiler and compatible device
RUN_CUDA=1 bash tools/check.sh
```

Set `NVCC` and `ARCH` if your compiler path or target differs from the defaults. The [offline verification log](results/verification.txt) covers the CPU suite. The [parallel circuit run](results/check.txt) records the CUDA tree test. The [two-polarization sweep](docs/Receiver.md#reproduction) and [nonlinear collision suite](docs/Collision.md#reproduce-or-challenge-this-result) run separately. The [directed interval check](docs/SelfCertificate.md#reproduce-the-bound) needs x86-64 with SSE4.1. Use [Docker](docs/Reproduction.md) to build the CPU environment. Success includes reproducing the expected negative controls. Run `python3 tools/check_proofs.py` for the standard-library proofs. Run `python3 tools/check_optical.py --fetch` for the [real analysis proof](docs/Proof.md).

| Lean file | Checked statements | Scope |
|---|---:|---|
| [History.lean](formal/History.lean) | 19 | Record ambiguity, rail margins, accounting and conditional finite-tree composition |
| [Transport.lean](formal/Transport.lean) | 13 | Area invariants and aligned transport identities, including telescoping a discrete flux |
| [Interface.lean](formal/Interface.lean) | 14 | Fork and adder, synchronous XOR obstruction, budget recurrence, flux identities and constants for the slot bound |
| [Localized.lean](formal/Localized.lean) | 18 | Phase symmetry, mixed response, derivative scaling, angular budget and finite arithmetic for the initial data |
| [Scaling.lean](formal/Scaling.lean) | 17 | Width and overlap inequalities, pulse counts and finite curvature accounting |
| [Sign.lean](formal/Sign.lean) | 15 | Rational enclosures and positivity of the exported first-variation gaps and Bernstein coefficients |
| [NullGeometry.lean](formal/NullGeometry.lean) | 10 | Cancellation, symmetry and the linear coefficient at contact |
| [Front.lean](formal/Front.lean) | 7 | Tensor contractions, contact geometry and margin arithmetic |
| [SelfCertificate.lean](formal/SelfCertificate.lean) | 5 | Degree and remainder bounds, recorded dyadic endpoints |
| [WeakGate.lean](formal/WeakGate.lean) | 17 | Sign margins and algebra for the scalar reuse bounds |
| [Pump.lean](formal/Pump.lean) | 16 | Common-field cancellation, history contrasts, reversible rotation and restoration bounds |
| [Coherence.lean](formal/Coherence.lean) | 17 | Sharp rational error, complex cubic identities, path tolerances and scalar ambiguity |
| [OperatingWindow.lean](formal/OperatingWindow.lean) | 16 | Common settings, endpoint uncertainty, optimal clearance and signed projection errors |
| [Background.lean](formal/Background.lean) | 16 | Common subtraction, midpoint optimality and reconstruction from Gram matrices |
| [Causal.lean](formal/Causal.lean) | 15 | Travel budgets, target clearance, overlap, uncertainty and crossing times |
| [Timing.lean](formal/Timing.lean) | 25 | Four-support contact, contrasts, sign cancellation and the conditional amplifier bound |
| [Separation.lean](formal/Separation.lean) | 18 | Opposite-label separation, robust gain, affine and smooth receiver requirements |
| [Robustness.lean](formal/Robustness.lean) | 8 | Reflection errors, directional gain and pump jitter arithmetic |
| [Parametric.lean](formal/Parametric.lean) | 20 | Power and phase invariants, weighted differences, splitter identities and mixer margin |
| [Occupation.lean](formal/Occupation.lean) | 14 | Zero preservation, scalar restoration and alignment identities |
| [Newtonian.lean](formal/Newtonian.lean) | 11 | Conditional section readings, history and obstruction to direct reuse |
| [PairVerdict.lean](formal/PairVerdict.lean) | 11 | Joint readout, optimal subtraction and reflection inequalities |
| [Polar.lean](formal/Polar.lean) | 17 | Reciprocal-amplitude identities and finite component bounds |
| [Arms.lean](formal/Arms.lean) | 11 | Quartic routing, path counts and scalar error checks |
| [Bridge.lean](formal/Bridge.lean) | 9 | Minimum amplification cost, hierarchy and integer clock |
| [Carrier.lean](formal/Carrier.lean) | 12 | Frequency ratios, bandwidth and exclusion of stationary cycles |
| [Helicity.lean](formal/Helicity.lean) | 14 | Invariant polarization, signed product and cancellations given the coefficient table |
| [Relay.lean](formal/Relay.lean) | 12 | Bounds on constants, margin arithmetic and conditional induction |
| [Detuning.lean](formal/Detuning.lean) | 7 | Common velocity cancellation, projected shifts, energy and fixed receiver offsets |
| [Handoff.lean](formal/Handoff.lean) | 6 | Spin rotation, phase propagation, chord defect, action accounting and detector errors |
| [Window.lean](formal/Window.lean) | 8 | Detector exchange, affine pedestal cancellation, axial dispersion, spin and overlap identities |
| [Shape.lean](formal/Shape.lean) | 8 | Moving centers, Gaussian squares, fixed axes, shift costs and four-current comparison |
| [Budget.lean](formal/Budget.lean) | 8 | Feedback elimination, scaled terminal ceilings, empty seed and sampling identities |
| [Diffraction.lean](formal/Diffraction.lean) | 9 | Frequency signs, cubic differences, scaled feedback, branch decay and detector products |
| [Crossings.lean](formal/Crossings.lean) | 9 | Pump division, time partitions, triple products, speed and pointing allowances |
| [Transfer.lean](formal/Transfer.lean) | 11 | Frequency exchange, projection, orbital inertia, polarity and clock counts |
| [Bright.lean](formal/Bright.lean) | 10 | Chord and azimuth identities, phase cancellation, reaction torques and reference subtraction |
| [Leveling.lean](formal/Leveling.lean) | 10 | Mass transfer, projected force derivatives, sensing reserve, spectral cuts and a clock counterexample |
| [Pilots.lean](formal/Pilots.lean) | 12 | Fiber and timing identities, signed weights and bounds |
| [Receiver.lean](formal/Receiver.lean) | 10 | Ray intersection and reflection, support work, kernel and angular identities |
| [Head.lean](formal/Head.lean) | 12 | Mass symmetry, lever torque, ring modes, calibration and interpolation identities |
| [Reference.lean](formal/Reference.lean) | 7 | Frame reaction and common-mode subtraction, forced exchange, action balances and characteristic determinant |
| [Action.lean](formal/Action.lean) | 3 | Quadrature gain and two-port deficit |
| [Attribution.lean](formal/Attribution.lean) | 7 | Force attribution and arm combinations |
| [Balanced.lean](formal/Balanced.lean) | 6 | Rigid moments and loaded half-adder |
| [Carry.lean](formal/Carry.lean) | 5 | Full adder, history, ripple induction and echo recurrence |
| [Conversion.lean](formal/Conversion.lean) | 17 | Ray maps and frequency transfer |
| [Cubic.lean](formal/Cubic.lean) | 7 | Cubic support and algebra |
| [Emission.lean](formal/Emission.lean) | 8 | Source and clock identities |
| [EnergyBounds.lean](formal/EnergyBounds.lean) | 6 | Energy estimates |
| [Forward.lean](formal/Forward.lean) | 7 | Forward scattering algebra |
| [Impulse.lean](formal/Impulse.lean) | 8 | Pulse and receiver identities |
| [Pulse.lean](formal/Pulse.lean) | 5 | Pulse timing and smoothing |
| [Radiation.lean](formal/Radiation.lean) | 9 | Radiation and scaling identities |
| [Resonator.lean](formal/Resonator.lean) | 7 | Restoration and resonator identities |
| [Reversal.lean](formal/Reversal.lean) | 10 | Carrier reversal |
| [Settling.lean](formal/Settling.lean) | 5 | Receiver settling |
| [Torsion.lean](formal/Torsion.lean) | 9 | Moving masses and propagation bounds |
| [Optical.lean](formal/analysis/Optical.lean) | 29 | Real trajectories, first variations, finite differences and shared rotation |

The standard-library suite checks 643 statements across 58 files. The [Mathlib package](docs/Proof.md) checks 29 more, for **672** in total. Every local theorem has an axiom report. There are no admitted proofs or custom axioms. The external three-body approximation is an explicit premise. The mixed Einstein calculation, Fourier estimates, interval programs, numerical evolutions and physical realization are outside these proofs. All 300 unit tests run in the CPU suite.

To rebuild the paper with a full TeX Live installation, run `python3 tools/publication.py --build` from the repository root. The [source](paper/GravityComputer.tex) uses four numerical plots and three [bench illustrations](paper/figures). Rebuild the plots from the archived data with Matplotlib using the [pump plot](tools/critical_plot.py), the [causal plot](tools/adaptive_plot.py), the [delayed-pump plot](tools/delay_plot.py) and the [optical switch plot](tools/switch_plot.py).

Equations use ordinary text and local high-resolution images so readers can see them without a math renderer. Run `python3 tools/math_pages.py` to check all pages against their [editable sources](tools/math-source). See the [rebuild instructions](docs/Reproduction.md#equations-on-github).

## License

The code and formal proofs use the [MIT license](LICENSE). The paper, including its TeX source and original figures, uses [CC BY 4.0](paper/LICENSE.md).

[source]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L134-L156
[restore]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17896-L17901
