# Follow one bit through two gates

Take four switches labelled A, B, U and V. Set them to **0, 1, 1, 0**. We want a machine to do three things. It should compute a bit P from A and B, give that answer to two different receivers, and let each receiver use P with its own input.

The rule is NAND. Two ones give zero. Every other pair gives one.

~~~text
                    A = 0       B = 1
                        ↘       ↙
                         P = 1
                        ↙     ↘
             U = 1 → left     right ← V = 0
                       0        1
                       ↓        ↓
            next load  1        0  next load
~~~

The last two loads each have a fixed second input of one, so they invert their neighbors. The five answers in order must be **1, 0, 1, 1, 0**. We could check this table with a few lines of code. What we want to find out is whether one physical interaction can leave the apparatus ready for the next one.

The [SDK guide](../SDK.md) lets you run three parts of this investigation from a terminal. Use the Python trace to inspect the computational record, the balance model to vary the detector errors and the wave model to change the observation window.

## Make the inputs out of matter

Suspend a horizontal wheel from a wire. Put small weights around its rim. Each weight attracts every weight on a neighboring wheel. For two masses m and M a distance r apart the pull is GmM/r². A force through the hub cannot turn the wheel. A force across the rim can. Multiply the sideways part of each pull by its distance from the axis, keeping track of direction, and add the torques.

In the [eight-tip design](Balanced.md) the heavy weights are 450 g, the light ones 50 g. They alternate around a rim of radius 10 cm. Neighboring hubs are 25 cm apart. A turn of 22.5° either way from neutral puts a different pattern of masses near the receiver. The two positions represent the two bits. At a neutral receiver a 0 contributes about +97.23 pN m and a 1 contributes −97.23 pN m.

For our inputs 0 and 1 the pulls cancel to leading order. A small fixed positive torque of 97.23 pN m decides the sign. Two ones would more than cancel it. With a wire stiffness of 10⁻⁵ N m per radian the nominal twist in our example is

    angle = torque / stiffness
          = 97.23 × 10⁻¹² / 10⁻⁵ radians
          = 9.723 microradians.

A neighboring wheel expects a turn of 0.393 radians. That is about forty thousand times larger. Where does that motion come from?

## Turn a receiver into a source

Light reflects off the wheel. A small rotation shifts the spot across a split detector. The difference between its two currents charges a capacitor. A clock changes the circuit from sensing to positive feedback, which drives the voltage toward a stable positive or negative value. An electrical actuator uses that voltage to rotate the same wheel. The [read and hold equations](Carry.md) describe the gain and settling time.

The power supply does the mechanical work. Gravity determines which way the actuator turns. The clock knows when to switch connections, but it has no access to the truth table. The wheel that just read A and B now attracts the wheels on both sides. The children feel different total torques because U and V differ.

Open the [seven-wheel simulation](../examples/reference.html) offline. Select **Wheel minus reference** and set A, B, U, V to 0, 1, 1, 0. Read the five writes in order. Change only V to one. The parent stays at one, the right child changes to zero and its load changes to one. Look at the analog readings too. The forces from distant wheels need not stay fixed when V moves.

## Make the experiment fail

Keep the inputs at 0, 1, 1, 1. Select **Wheel against frame**. All five writes go wrong. When a motor turns a wheel, the motor exerts a reaction on its mounting. The frame can rotate enough to counterfeit the first bit.

The proposed remedy is to hang a sphere above each wheel on its own wire. Gravity exerts no torque about the center of a perfectly spherical mass with uniform density. Frame acceleration still twists the suspension. If the two suspensions respond alike, subtracting the sphere's angle from the wheel's angle cancels the shared acceleration. Select **Wheel minus reference**, then deliberately slow the reference. The [motion equations](Yaw.md) also include the sphere's gravitational attraction on the other wheels.

The reference moves thermally. Open [Inside the signal band](../examples/stability.html) and find the mechanical controls. At 300 K the predicted differential motion is about 72 nanoradians rms. The proposed thermal allowance is 729 nanoradians. Reduce that allowance to 2% of the bias angle and the calculated upper bound rises sharply. It counts excursions throughout a read, including between samples. A crossing need not cause a wrong write. The [thermal test](Thermal.md) explains why a day of noise measurements would be useful even though it could never establish the tiny predicted tail.

Open [What reaches the receiver?](../examples/handoff.html). Each current is hundreds of nanoamps. Subtracting them leaves a signal of about eight nanoamps. Choose **Inject 1% mismatch**. The wheel still leads its reference by the same angle, yet the target becomes −4.358. The [two-mirror experiment](Readout.md) gives a way to catch this mistake before measuring gravity.

Now [exchange the light paths](../examples/window.html). The first reading is still negative. In the second exposure each detector sees the other mirror. Reverse the subtraction as well and the result is +30.436. Their mean is +13.039. Select **Limit each slot before averaging** to see why a real circuit needs enough voltage range. Then put the error **On the two beams**. The wrong sign returns. The [bench test](BeamSwap.md) explains how to tell the two errors apart.

In [Keep the sign](../examples/shape.html), keep the mirrors still and change the power of either beam. Both products include both beams, so dimming one cannot reverse the sign. Set both powers to 98% and change the half gain error from 20 to 600 parts per million. The indicated twist reverses. The [four-current test](CrossRead.md) distinguishes these two errors.

Now [delay the left halves](../examples/budget.html). With one exposure and 100 µs of skew the two halves see slightly different illumination. The error repeats every 10 ms. Change the ripple phase and watch the sign. Select **Two exposures** to average opposite parts of the cycle before multiplying. The [timing margin](Sampling.md) explains why this control needs a limit on mirror speed.

Try [Make a mirror lie](../examples/diffraction.html). The powers now change in short bursts. Select 100 µs, then 0.8 µs. The two mirrors never move. The [shutter calculation](Shutter.md) uses only the size of the power changes and the overlap of the two exposures.

In [Read a moving mirror](../examples/crossings.html), the source has already been turning other wheels. The detector sees the last quiet part of the read. Leave the pointing allowance at 97.23 nrad and change the skew from 0.8 to 3 µs. The bound drops below ten. This only means that the [guarantee](Speed.md) runs out. At 100 µs the simulation actually misses 28 writes.

## Find out which force did the computing

Turning off gravity in a simulation is easy. Turning it off on a laboratory bench is impossible. A separate [charge model](Controls.md) makes the point uncomfortable. It can produce all 80 correct writes with gravity absent.

The proposed bench test changes the hidden mass pattern while keeping the outer shells and clock the same. Independently reverse the source angle and the heavy and light inserts on both wheels. Average the eight readings with alternating signs. A disturbance that ignores any one reversal cancels in that average. A disturbance that follows all three can survive. That is why the test also needs sham exchanges, a new separation, and records of tilt and charge.

The predicted component has magnitude 72.07 pN m at 25 cm and 12.04 pN m at 30 cm. These are the results of a particular subtraction across eight settings. The 97.23 pN m used for logic is the entire torque from one neighbor in one setting. [Inspect the two observables](Balanced.md#what-to-measure-first) before comparing a measurement with either number.

## Carry the answer into an addition

A carry is a useful test because a single faulty connection can change several digits. In [the four-bit adder](../examples/carry.html), choose **All wheels**, add 15 and 0 and set the incoming carry to 1. In binary the low bit adds 1 + 0 + 1. It writes zero and carries one. This repeats at every digit.

At tick 16 site 9 holds a copy of the carry. At tick 17 site 10 feels the pull of that same wheel. Select **Finish**. Each retained group of eight labels reads `00110011`. The first two labels in each group are duplicate sum bits. Together with the final carry at site 33 they give binary 10000, or 16.

Select **Cut 9 ↔ 10 after tick 16**. The first digit finishes, but the displayed result is 18. Now select **Gravity off**. The display reads 16 again. Try other inputs and watch it stay there. The two copies disagree and the input record is lost.

Why keep a record? The parent answer 1 could have come from 00, 01 or 10. A reversible device has to leave three distinguishable states somewhere else. The [full set of trajectories](../results/carry.csv) distinguishes the original input words before clearing. Clearing is a separate physical operation. The browser uses a settled approximation. The trajectories integrate motion and feedback through all 64 ticks. Those 512 runs assume fixed supports.

Now open [Two additions on one rail](../examples/line.html). In this experiment each wheel has a suspended reference. Clear the first word, keep the frame and wheels moving and add 3 and 5. Compare the two displays with gravity removed. The second catches the false answer that the first missed. The [record of all 424 nominal writes](../results/line.txt) tests both histories. Move the width slider to see what an additional digit costs. The calculation assumes [one rigid yaw mode](Line.md).

Next [shake the middle station](../examples/mounts.html). Choose the soft suspension. Look at the two error counts for a clocked run. Zero sign errors can coexist with 80 missed levels. The [mechanical calibration](Mounts.md) measures how much a neighboring receiver follows the mount.

Now [level the apparatus](../examples/leveling.html). Select **Tilt 60 µrad**. Earth pulls harder on the heavy side than a neighboring wheel normally does. Select **Balance tips**. All 80 writes pass at this setting in the table, even though the [worst-case estimate](Leveling.md) still cannot guarantee them for arbitrary installation errors. Select **Tilt 60 µrad** again and check the spring adjustment box. Now the rail turns with all seven axes. A fixed spring offset leaves 1.2765 pN m of wheel margin. The adjustment must match the installation before any data arrive.

Then [shake the clamp](../examples/suspension.html). With a 150 µm fiber, switch between the two modes. At the upper one a 1 nm drive moves the hub by 86.13 nm. Increase the diameter to 161 µm. The fiber needs to be longer to twist as easily. It runs into the reference sphere. [Fit a suspension](Suspension.md) to see why strength and space compete.

[Move the mirror](../examples/receiver.html) one micrometre with the beam at 45°. The unwanted shift exceeds a neighboring wheel’s signal. Choose **Head on** and keep the same twist. The spot still reports the twist. [Follow word 0110](Moving.md) to see how that change affects both children, then check the voltage column. A wheel can land at the right angle after a poor read.

[Balance a support](../examples/head.html). At station 3 the local weight pulls with −170.162 pN m. The other six contribute +54.676 pN m. Press **Reverse**, then **Balance**. The cancellation at neutral is a symmetry of the tips. Move to station 0 and put all the mass on one side. Why is the error larger? The nearest station on the left is missing. The [loaded mirror calculation](Head.md) follows the errors when the wheel swings and turns.

## Replace the wheels with waves

A gravitational wave alternately stretches and squeezes transverse distances. A second wave travels through that changing geometry. We can ask whether their interaction creates an outgoing wave that both children can reuse. To answer, we need to specify what each child accepts, including frequency, direction, polarization, amplitude, phase and arrival time.

The [spectral relay](../examples/relay_lab.html) starts by supplying the required paths and gains. At three frequencies the four input switches give 16³ = 4,096 patterns. The specified relay passes them. Choose **All occupied** and **Unity gains** and turn one phase by 60°. The intensities can remain unchanged while the answer changes. That makes relative phase part of the signal.

Now try to obtain the assumed paths from gravity. In one four-wave geometry a 600 Hz output has to become two 800 Hz inputs and two 500 Hz inputs. The [converter experiment](../examples/conversion_lab.html) can give those frequencies to four prepared rays. Along the background wave a symmetry preserves a combination of frequency and direction. The actual 600 Hz output carries the wrong value to take any of those paths directly. [Tilting the background](Reversal.md) can match one input. The [action bound](Action.md) explains why a linear converter preserving positive wave action still cannot deliver two undiminished copies.

A second geometry keeps the carrier frequency fixed. Here a shared energy supply opens a path for energy to pass between the two intended outputs. In [the wave panel](../examples/stability.html), leave the self shift at 1. Turn the fixed offsets on and sweep the input from 0.646 to 0.714. The [energy calculation](Detuning.md) excludes simultaneous success without those offsets in this model. With them both magnitudes finish in the shaded region. The phase error still travels on, and the prescribed shifts have no demonstrated gravitational implementation.

Follow one crest from the parent to a child. Use the [rotated receivers](../examples/handoff.html) with a phase error of 70 milliradians and a roll of 10. The children receive errors of −50 and −90. Each child reverses the sign again. The [wave calculation](Handoff.md) explains the factor of two and why collecting the wave over a finite area may be harder than matching its direction.

In [Catch a spreading wave](../examples/window.html), start with **Nominal**. The two input magnitudes read 0.6789 and 0.6796. Slide the clock error to 100 µs. The bars hardly move, yet the phase changes by over half a radian. Choose **Long flight** to see both bars fall short. The [finite packet calculation](PacketLink.md) separates loss from unwanted beams, and explains why an ideal reading still leaves a physical gate to build.

In [Keep the pulse wide](../examples/shape.html) the pump samples the arriving field itself. Follow arm one for 64 crossings. With fixed rolls the narrowest width is 0.088045 of a pump radius. Alternating rolls gives 0.343393. Look at the norm column before deciding which to use. The [line integral](Shape.md) explains why the wider pulse can be weaker.

In [Connect both children](../examples/budget.html), choose **Stronger drive**. The first link reads 0.052823. Turn the children off at the same drive. The link falls to 0.052615. A child can put energy into its own input. Compare all four terminals with the unit seed before declaring success. The [loaded calculation](Budget.md) tracks every field and gives a separate small-field obstruction.

For a wave that spreads, try [Listen for a difference](../examples/diffraction.html). Imagine subtracting two runs with opposite data pulses. At depth two, each of four outputs retains at most 14/51 of the input difference in this model. Drag the slider to 64. Combining all the outputs still leaves less than 1.43%. The [derivation](Diffraction.md) counts every path through a pump and explains where the model departs from gravity.

Now try [Divide the pump energy](../examples/crossings.html). Put everything into the parent. Both fifth-order responses vanish because no local pump is left. Move the slider to half. The upper limit peaks here. The [calculation](Crossings.md) follows the whole intermediate field, even during the first interaction.

In [Did the probe gain energy?](../examples/line.html), a single pump meets an opposing probe. Lower the fractional radius from 0.002 to 0.001. Compare the energy bound for the whole beam with the amplitude bound for two empty patches. The [conservation equations](Transfer.md) explain why those bounds scale differently.

[Move the pump](../examples/mounts.html) by 30,000 km. The receivers now share the original probe. Compare the change at a receiver with the much smaller quantity that may carry the input bit, the [difference between two pump fields](Bright.md).

Try [Narrow the receiver](../examples/leveling.html) for one second and one hour. The first zero moves from 1 Hz off center to about 0.000278 Hz. The orange line stays fixed. A narrower filter has steeper sides, but the same heights of successive peaks. [Count the rises and falls](Passband.md) to bound how much energy can cross the band edge.

Now suppose you only count the front half of a pulse. Delay it slightly and you count less energy. [Move the opening time](../examples/suspension.html) using four early pulses. Choose **Between pilots**. The negative weight subtracts a delay. The [arrival calculation](Arrival.md) shows why these four readings suffice for the leading phase and what remains when the probe has to pay for them.

[Resize the collecting disk](../examples/receiver.html). Cover the distance light travels during a 0.278 s exposure. Even the best beam in the specified cone can place less than one percent of its total squared amplitude there. The [disk calculation](Collector.md) works backwards from the fraction you want. It says how much of one timing pulse is available before asking how to separate it from the others.

Try [Separate four pilots](../examples/head.html) at 900 Hz. Start with **Short light time**. Watch the second bar even though only the central channel sends a pulse. Choose **Wide array** and compare the leakage, the error gain and the light time. A wider disk helps distinguish wave directions. It also puts the rim farther from the clock. The [four-field fit](Array.md) needs known shapes and relative phases.

The same five answers from the top of this page remain the test. An autonomous radiation experiment would have to produce them from the actual parent field, let both children spend finite pump energy, show where the history goes and leave the resulting waves accessible to further gates. The [research guide](../Research.md) explains what the field equations already supply. The [experiment plan](Program.md) sets out the measurements that could rule out each proposed mechanism.
