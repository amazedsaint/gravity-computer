# Gravity Computer research guide

[Quick start](README.md) · [Frequency conversion](docs/Conversion.md) · [SDK](#run-the-research-sdk) · [Two receivers](#two-receivers-can-read-nand) · [Information and energy](#where-does-the-past-go) · [Reproduction](docs/Reproduction.md)

**Can one gravitational source drive two gates that become the same kind of source?** A NAND gate returns 0 when both inputs are 1 and returns 1 otherwise. To build a computer, each answer must arrive at two more gates as a reusable physical signal. Reading a bit on an instrument only tests part of that requirement.

In a clocked hybrid simulation, intersite gravity carries signals between moving masses. Local optical sensing and electrical power restore the output. All 512 four-bit trials returned the correct sum and a distinct input record. The hardware remains untested. **A finite-energy network driven by gravity alone remains unproved.**

[Worked example](docs/Guide.md) · [Paper](paper/GravityComputer.pdf) · [Research dependencies](docs/Program.md) · [Reproduction commands](docs/Reproduction.md)

## Choose a result by what was simulated

| Question | Model and scope | Evidence |
|---|---|---|
| Do both children work with independent inputs? | Seven moving balances, 16 input words, 80 writes. The data path is gravitational by construction. | [Model](docs/Torsion.md) · [Direct integration](results/torsion_check.txt) · [Stray-force control](docs/Controls.md) |
| Can a clock program implement general circuits? | Register exchange with coupled dynamics, then discrete replay of compiled circuits. The 185-site example tests 256 four-bit operand pairs with carry in fixed to zero. | [Compiler](docs/Torsion.md#programming-routing-and-an-obstruction) · [Counts](results/torsion.txt) |
| Can the carry move in a dynamical calculation? | A dedicated 35-wheel schedule integrates all tip forces, powered holds and an independently varied carry in. | [Circuit](docs/Carry.md) · [Trajectories](results/carry.csv) · [Control runs](results/carry.txt) |
| Can a wave circuit restore and branch? | Specified transport and fresh references in a spectral relay. A separate optical model has finite-duration pulses. | [4,096 relay patterns](docs/RelayTest.md) · [Pulse arithmetic](docs/WaveArithmetic.md) |
| Does a gravitational background supply a reusable signal? | Aligned, tilted and reversing wave regions, finite sources and elastic readout. The positive-action bound requires complete linear scattering and fixed pumps. | [Geometry](docs/Reversal.md) · [Gain](docs/Action.md) · [Receiver](docs/Bar.md) |
| What can be tested in the lab? | Blinded mass exchanges can test force attribution. The multiplier circuit tests an analog restoring law. | [Mass calibration](docs/Balanced.md#what-to-measure-first) · [Electronic prototype](docs/Tabletop.md) |

For independent checks, use the [CPU conversion sweep](docs/Conversion.md#with-a-cpu), [finite-packet data](results/packet.txt), [energy bounds](results/energy.txt), [competing channels](docs/EnergyBounds.md#where-does-a-competing-route-open), [tensor calculation](experiments/resonance/spin_pp.py) and [optical proof reports](results/optical_proof.txt).

## What can drive an output outside the allowed band?

**Mechanical noise.** A [continuous crossing bound](docs/Thermal.md) treats wheel motion and differential readout separately. Under stationary viscous baths at 300 K, leaving the thermal allowances during a 3.624-hour word has probability below 1.2 × 10⁻²². Every one of the [80 simulated writes](results/thermal.txt) survives on a shared moving support. The Gaussian assumption requires experimental testing. Electrical pickup and mechanical vibration have separate budgets.

**Frequency shifts.** Six phase rates reduce to [two mismatches](docs/Detuning.md) for the magnitudes. For a particular intensity law at unit strength, conservation of energy forbids two simultaneous restored amplitudes at every duration without correction. Two fixed offsets give a [certified interval](results/detuning_bounds.txt) across the 5% seed band. A [finite overlap control](results/detuned.txt) shows how the band can fail. The diagonal law and envelopes are test assumptions. Phase errors still propagate.

[Experiment with the margins](examples/stability.html) · [Reproduce both calculations](docs/Reproduction.md#thermal-motion-and-frequency-shifts)

## What happens when both outputs share a physical system?

In a [seven-wheel fork on a movable frame](docs/Yaw.md), the support reacts to the motion of the sources. Ten of 80 writes fail with a frame-relative reading. A spherical reference on each suspension cancels the common acceleration in the matched model. All 80 writes then pass, while disabling gravity spoils 36. [Compare both mechanical solvers](results/yaw.txt) and [audit the bounds](results/yaw_bounds.txt).

In a [six-mode wave model](docs/Exchange.md), two resonances sharing a pump force a third that couples the outputs. The local vacuum coefficients are exact. In a reduced Hamiltonian with unequal pumps and depletion, both output magnitudes return inside a 5% band. Phase errors can accumulate. Deriving the diagonal shifts, packet overlaps and routing in a common spacetime remains open. [Inspect the contractions](results/exchange.txt) · [Check the integer enclosure](results/exchange_bounds.txt) · [Try the interactive experiment](examples/reference.html).

## Can the carry travel without a wire?

**A simulated line of 35 wheels added two four-bit numbers and an incoming carry.** At the digit boundary, the wheel holding the outgoing carry becomes the next input. The final positions also identify the original operands. In the settled model, removing one gravitational interaction spoiled 256 of 512 sums. Local electrical supplies, optical sensing and a fixed clock are essential. The physical apparatus remains unbuilt.

[Run the four-bit adder](examples/carry.html) · [Derive the circuit and its power requirements](docs/Carry.md) · [Inspect every input](results/carry.csv) · [Check the discrete proofs](formal/Carry.lean)

A [supported optical mirror](docs/Bar.md) can reduce the disturbance from a pulsed gravitational source. The same elastic support reverses the response to a light pulse after ten microseconds in the modeled device. This limits its use as a receiver.

## Can turning a wave make two copies?

A series of [differently oriented gravitational converters](docs/Action.md) can change frequency and concentrate a beam. For complete linear scattering with fixed pumps and positive-frequency preservation, the wave-action norm of the difference between two symbols stays constant. Two equally served orthogonal modes each receive at most 1/√2 of that difference in normalized amplitude. The [gain calculation](results/action.txt) quantifies what a phase-sensitive interaction would have to add.

## Can moving masses add two bits?

**Nine simulated balances produced two copies each of the sum and carry.** Each rotor carries eight identical outer shells with alternating heavy and light cores. Both stored values put the shells in the same places. Gravity transmits the data in this model. Local optical and electrical components supply the gain. The four input words required 56 writes. All passed in two mechanical solvers. Removing gravity or equalizing the masses caused 25 wrong writes in each case.

[Explore the half-adder](examples/balanced.html) · [Derive the gate and audit the bench design](docs/Balanced.md) · [Read the mechanical energy ledger](results/balanced.txt)

A [twelvefold radiation source](docs/Bundle.md) protects each modeled free arm individually while keeping three folded optical signals distinct. It requires extraordinary energy and tightly controlled symmetry. Neither experiment establishes an autonomous gravitational computer.

## How would we know that gravity carried the bit?

An electrical imitation gets **all 80 writes right** in a seven-rotor simulation with gravity turned off. Opposite charges on adjacent sites can reproduce the same attraction. A laboratory test can move dense inserts inside fixed conducting shells to change gravity while keeping the exterior alike. At 20 cm pitch the predicted change isolated by the test is 7.65 µrad. The experiment has yet to be built.

[Try the force controls](examples/controls.html) · [Read the bench protocol](docs/Controls.md) · [Compare both solvers](results/controls.txt)

A separate [finite optical arm calculation](docs/Radar.md) finds a fourfold source error that survives averaging two perpendicular readings. Eight precisely weighted directions suffice for the specified two-control disturbance budget in a free, first-order model. Small errors in the weights can spoil the cancellation. [Inspect the arm measurements](results/radar.txt).

## Can a moving mass pass the answer on?

**Yes, in a clocked hybrid model.** Two neighboring torsion balances pull on a third. Its twist sets a local optical and electrostatic drive. The same masses turn far enough to drive two more balances by gravity. Local power supplies the gain. Gravity carries the data between cells.

Seven simulated balances made 80 correct writes across all 16 input words. Removing all intersite forces caused 36 wrong writes. The first bench test would look for a 12.3 µrad swing while checking for stray forces. No apparatus has been tested. The general compiler uses Boolean replay for its 185-site adder. The [35-wheel design](docs/Carry.md) integrates the coupled dynamics for a dedicated program.

A [damping calculation](docs/Torsion.md#how-closely-must-the-damping-be-tuned) gives a 52.55 minute tick for balances within 4% of critical damping. At twice critical damping, [320 of 1,280 writes fail](results/damping.txt) under the same clock and error test.

[Try seven rotors](examples/torsion.html) · [Read the construction and bench test](docs/Torsion.md) · [Check all 80 writes](results/torsion_check.txt) · [Inspect the logic replay](results/torsion.txt)

A purely radiative computer remains open. A [calculation with absorber recoil](docs/Recoil.md) shows why a receiver that is quiet at pulse arrival can move too far by readout.

## Can a short signal operate a slow gate?

**In a powered optomechanical model, yes.** A short light pulse pushes a mirror. A timed cavity pulse reads the motion near its peak. The output drives two children, which drive four more gates. A bound on drift, force imbalance and residual motion gives a reusable operating interval without measuring the bit between stages.

A proposed gravity input uses three finite Gaussian beams and a moving-mirror phase screen. It needs an extraordinary source and exposes the children to unwanted tidal motion. One radial placement fails. The output signals are optical and the pumps are external.

[Explore the clock timing](examples/impulse.html) · [Read the derivation and bench test](docs/Impulse.md) · [Check finite apertures](results/aperture_check.txt) · [Inspect the pulse data](results/impulse.txt)

## Where does the restoration curve occur naturally?

A nonrotating black hole gives the exact curve **2f/(1+f²)** in a relative phase of gravitational waves. Here f is scaled frequency. For equal in-phase incident parity pairs, getting at least 95% of the maximum quadrature returns less than 0.15% of the incident energy, even for a broad packet.

A powered optical cavity gives the same curve with mechanical detuning as its argument. Two stages send continuous signals to two child gates in a reduced optomechanical model. The example fails a room-temperature noise check. Connecting it to a gravitational signal remains open.

[Compare physical options](docs/Resonator.md) · [Prove the return bound](docs/Parity.md) · [Try both experiments](examples/resonator.html) · [Inspect the radial data](results/parity_scatter.txt)

## What changes when the source and receiver can move?

A conserved emitter sends two opposite pulses. A freely falling clock cancels the logarithmic part of the incoming ray delay. Fold the paths with three falling mirrors and the mirror motion produces a measurable phase in linear geometric optics. One supplied optical probe then gives two NAND power readings with a fixed phase trim. The relative phase records whether zero or one control was active.

**Power is still missing.** At 1064 nm this geometry needs 2.58 × 10³⁶ J per active control. Two children powered solely by the probe would need at least twice that between them, even with perfect conversion. No autonomous trigger is established.

[Try the timing and phase controls](examples/emission.html) · [Read the finite-source analysis](docs/Emission.md) · [Build the voltage test](docs/Emission.md#smallest-bench-test) · [Check the data](results/emission.txt)

## Can we correct amplitude without introducing ringing?

A two-multiplier electrical model reduces a 10% amplitude error to less than 0.56% in 500 µs with a held drive, explicit reset and a bounded feedback delay. Equal time constants allow overshoot. A separate contraction estimate controls internal perturbations. The vacuum calculation has no demonstrated equivalent.

[Try the switching controls](examples/settling.html) · [Read the stability proof](docs/Settling.md) · [Check the simulated responses](results/settling.txt)

## Near-forward transfer and reading the count

The [vacuum calculation](docs/Forward.md) bounds two outgoing terms as the angles close and evaluates the finite-delay retarded integral in a fixed-angle geometry. The [phase model](docs/PhaseReadout.md) uses prescribed parallel null matter to create a measurable relative phase. [Change the input levels](examples/phase.html) to see how three paths separate counts. The probes need external preparation and readout. [Check the numerical controls](results/paths.txt).

## Repeating a frequency with two phase conjugations

The [cubic vacuum calculation](docs/Cubic.md) carries a shared field to two spacelike separated receiver centers. [Explore the delay](examples/cubic.html) and compare the [uniform amplitude bound](docs/CubicBound.md) with the explicit compact spectra. [Three electronic mixers](docs/Mixer.md) can test a failure of phase-based readout. This bench experiment uses electrical supplies.

## Pulse shapes and the pump budget

A [uniform energy estimate](docs/EnergyBounds.md) covers arbitrary spectra within two specified sets of seven input bands at every delay. The seventh power of spectral radius is sharp even for well separated packet centers. [Change the frequency and budget](examples/energy.html) to see what this implies for simultaneous transmission. The [Gaussian calculation](results/delay.txt) distinguishes the onset of delayed response from diffraction.

## Retarded radiation at two destinations

In the [finite-packet calculation](docs/FinitePackets.md), four incoming waves produce a field shared by two receivers. Three fresh packets at each receiver supply the other momenta. The signed seventh-order coefficient in each of two disjoint output bands is nonzero at large delay. Its strength falls as inverse distance. [Change the pump geometry](examples/radiation_lab.html) to see where unwanted resonances enter. A separate norm estimate proves a large loss in the narrow, weak four-input channel. These results establish neither restoration nor two live NANDs.

## Repeated carriers and finite beams

A [tilted gate](docs/Reversal.md) can send the carrier to one high slot at the next crossing. [Change the angle](examples/axis_lab.html) to check the conserved momentum and follow transverse errors. A [two-multiplier tabletop test](docs/Tabletop.md) separately implements the signed feedback law as a voltage. The [research plan](docs/Program.md) tracks what is missing for two independently powered child gates.

## What the converter actually delivers

Four sources emit the same frequency in different directions. A pair of gravitational pulses redirects the four waves. At their meeting point a stationary observer would register a frequency increase of one third on the X arms and a decrease of one sixth on the Y arms. The signal is concentrated into 79.06% of its initial transverse area.

The [clock experiment](docs/Conversion.md) measures the error in a finite burst. Try the [offline lab](examples/conversion_lab.html) to see why a longer burst eventually misses a fixed template. The [geometric argument](docs/ConversionProof.md), [pulse certificate](docs/TransportProof.md) and [polarization calculation](docs/SpinTransport.md) explain what is known between samples.

## Why use peaks in a spectrum?

OpenAI's [*Vacuum gravitational collapse I*][source] asks whether gravity can produce a singularity that a distant observer can see. The authors report a construction using incoming gravitational radiation in vacuum. Inside it, groups of narrow spectral peaks carry bits. A fixed program helps regenerate those peaks as the collapse proceeds.

One piece of their [restoration rule][restore] is easy to try on a calculator.

<p align="center"><img src="docs/equations/432e4e9fe0b68f3a7766.png" alt="ϕ(z)=(4&#124;z&#124;^(4)−&#124;z&#124;^(16))/(3)." width="202"></p>

Put in 0 and you get 0. Put in 1 and you get 1. The slope vanishes at both values, so a small amplitude error shrinks to second order. The manuscript uses four aligned spectra, scheduled amplifying paths and branching to regenerate digits. Our question concerns a particular interface between gates.

**Can one collision of gravitational waves send two clean answers into two more copies of the same gate, while the information about the inputs escapes in other radiation?**

**The localized experiment can read NAND at both receivers. It fails to restore two reusable gravitational inputs.** We found a pair of wave shapes that cancel the ordinary linear response. This lets the interaction determine the answer. The measured field remains far from a fresh input. We have yet to separate the history and deliver the two full waveforms to new gates.

The SDK includes a reversible reference model and a gate derived from classical optical field equations. The vacuum experiments test whether gravity alone can provide that interface. The arguments here stand independently of the manuscript's cosmic censorship claim.

[Research paper](paper/GravityComputer.pdf) · [SDK](#run-the-research-sdk) · [Eleven OpenAI manuscripts](docs/Sources.md) · [Auxiliary wave experiment](docs/Pump.md) · [Scalar NAND](#two-receivers-can-read-nand) · [Worked circuits](examples/README.md) · [Validation](docs/Receiver.md) · [Reproduce](docs/Reproduction.md)

## Can four gravitational waves drive a second interaction?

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

## What do the December 31 manuscripts imply?

The [source comparison](docs/Sources.md) distinguishes three questions that need different tests.

* **Can an internal spectral rule compute NAND?** Yes, in the [ideal spectral network](docs/Relay.md). Vacuum I requires a rule that preserves silence. A separate occupied reference track lets the [occupation code](docs/Occupation.md) meet that condition. With 4% data error and 0.1% reference error the sharp output error is below 2.596%. The two tracks still need physical routing and amplification.
* **Can our measured gravitational fields drive two more gates?** No in the tested configuration. On the finest grid even a joint processor that never increases distances has a [sharp worst error of 96.95%](docs/PairVerdict.md) for two opposite answers. The bound is specific to these observations and gain condition. Other gravitational architectures remain open.
* **Could three Newtonian bodies give two readings?** Under the [symplectic approximation theorem](docs/NewtonianReadout.md), a single common return iterate can put both signed answers within 3% of target in an adapted chart. Three of the four words leave the input region. The map cannot be iterated as the same gate without further preparation.

## Can the waves themselves drive a circuit?

**Yes for an ideal optical interaction. The tested gravitational channel fails.** Three sections of a material with a quadratic response can take two signed fields and a reference, draw power from fresh harmonic waves and emit two exact copies of the NAND answer. In the [three-stage design](docs/ExactSwitch.md) the derivatives with respect to both complex inputs vanish at all four clean words. The two children carry the signal directly into their next gates. Residual harmonics and unused coupler ports keep the information needed to reverse the ideal calculation.

![Optical transfer through three sections and waveform errors for two designs](docs/switch.svg)

The [real analysis proof](docs/Proof.md) verifies the nominal optical trajectories and quadratic error suppression in Lean. A [separate integer enclosure](docs/IndependentBounds.md) allows simultaneous 10% real and 1% imaginary data errors plus specified reference, pump, length and junction errors. It bounds each complex child error below **2.0%** for the three-stage design and **2.4%** for two stages. A [common phase rotation](docs/PhaseControl.md) still rotates both children.

With mild propagation effects, two independent simulations of the [four-bit adder](docs/WaveArithmetic.md) passed every wire on **256 of 256** ordered input pairs. In the ideal time-local order-64 model, an [interval lower bound](docs/AdderCheck.md) proves eight gate-78 failures that final output checks miss. A stronger disturbance setting passed all 16 forks and failed a one-bit adder. These are distinct tests. No device has been fabricated.

[Explore a switch](examples/wave_lab.html) · [Run the SDK](#run-the-research-sdk) · [Which wires fail?](docs/Edges.md) · [Experimental context](docs/ParametricSources.md) · [Reproduce](docs/Reproduction.md)

## What can we rule out for gravity?

* **Polarization tolerance.** With opposite auxiliary phases, a [reflection argument](docs/VacuumLimits.md) gives an exact obstruction for any reflection-equivariant gate accepting specified shape changes below 0.29%. The proof allows strong nonlinear dynamics.
* **Tuning near collapse.** A [conditional limit](docs/JitterLimit.md) rules out arbitrary weakening of the bits under fixed fractional pump jitter and explicit regularity or failure hypotheses. A finite-amplitude asymmetric design is still open.
* **Single-port recovery.** The [receiver bound](docs/Separation.md) tests any deterministic readout on the measured tensor at one port. In the [field measurements](docs/PortModes.md) a worst-case additive error radius of 3.2% of a fresh template makes opposite answers indistinguishable. Six [higher-resolution evolutions](docs/PortModes.md#two-opposite-answers-under-refinement) tested one pair requiring opposite signs. At 20.7 million cells, the two waveforms remained only 0.061 template units apart at either receiver. The 3.2% budget is hypothetical and independent of launch tolerances.
* **Using both ports together.** Two fixed linear filters recover the ordinary data amplitudes well enough to run the optical gate in simulation. Removing the measured nonlinear two-bit contribution leaves all 480 test forks successful. The optical stage supplies the useful nonlinear computation.

## Can two delayed pulses restore the outputs?

**None of 28 pump settings produced two reusable waves.** We moved the auxiliary energy into two separated pulses, reversed their signs independently and tested all four data words. The [128 evolutions and controls](docs/Delayed.md) show why it matters to measure the whole output. On the finest grid with all 16 sign combinations, the projection of the two-bit interaction onto the intended waveform rose by 31–46%. The norm of the interaction itself fell by about 1%. The best projection there was 1.47 × 10⁻⁸ against a target of 0.5.

![Central pulse calibration and the signed projection at both receivers](docs/delay.svg)

A fixed linear correction with a common offset would need [gain above 300,000](docs/TimingSDK.md#what-would-a-downstream-linear-amplifier-have-to-do) on these sampled fields. The [independent equation checks](docs/EquationsAudit.md) and an exact flat-wave calculation separate two sources of error. The weak evolution agrees closely with the discrete prediction, yet that prediction misses the exact central amplitude by nearly 20% at this resolution. A finer test must establish convergence before the measured changes can be attributed to gravity. The [research connections](docs/Connections.md) explain why focusing, transfer into the right waveform and switching another gate need separate tests.

## Does the pump focus before the data arrive?

**At strength 2,500 the pump appears to focus too early.** In the [adaptive study](docs/Adaptive.md) an [independent search](docs/Horizon.md) found a distorted marginal surface candidate by time 0.0625 on four grids. A slightly smaller surface had negative inward and outward expansions in every sampled direction. The same warning appeared with both inputs removed. At that time the fixed sphere alone still missed it.

![Fitted radius range and closest sampled ray at 32 cells per unit](docs/adaptive.svg)

At time 0.0625 the candidate extended to radius 0.425, while the nearest of the [34 tracked rays](docs/Rays.md) was still at radius 0.481. The first ray crossed the separate radius 0.375 sphere around time 0.427. Each bar shows sampled radii on a fitted surface. A crossing of curves in this plot cannot identify a shared event. The [travel calculation](docs/CausalSDK.md) explains what additional bounds would rule out influence from either input.

We exclude this launch from the search for a regular gate. A local numerical surface cannot establish an event horizon, a collapse threshold or the earliest causal path. The [data and checks](docs/Adaptive.md#reproduce) include early stops and failed searches.

## Does gravitational focusing help the gate?

The [vacuum experiment](docs/Pilot.md) measures two effects separately. First, we follow the inward and outward motion of light around an intense pump. Then, in runs that reach the receivers, we measure how much of the field has the correct shape and sign to drive a child. The [experiment goal and stopping rules](docs/Critical.md#experiment-goal) require both properties to be tested at a shared setting before claiming a working device.

![Isolated sphere and receiver measurements](docs/critical.svg)

At strength 10, the signed mixed projection at half width rose from 1.006 × 10⁻⁸ to 4.497 × 10⁻⁸ on the finest receiver grid. A clean child needs 0.5. The increase survived a smaller time step and a farther boundary. Halving the launch reduced the absolute interaction increment by about four. The full relative error rose from 1.007 to 36.342 at the nominal amplitude. Even the [best possible common subtraction](docs/Pilot.md#could-perfect-removal-of-the-pump-fix-the-error) leaves an error above 100%.

At strength 2,500, both future light expansions were negative everywhere we sampled on a sphere, with or without the data waves. This warns against using the setting. We lack a resolved dispersal endpoint, so this measurement cannot locate the collapse threshold.

## A gate that corrects phase errors

[OpenAI’s fifth vacuum paper](docs/Sources.md) shows how several precisely timed interactions can cancel first-order errors around one state. A signed bit has two states. We found a combination of three cubic interactions whose first derivatives vanish at **both +1 and −1**, for amplitude and phase errors alike.

    S(z) = z + conjugate(z)/2 − |z|² z/2

In the [complex gate model](docs/Coherent.md) every term in the NAND drive and the correction has its own gain and phase error. With 10% input errors, a 0.75% complex coefficient error budget keeps every output inside the input range. At 0.76% we give an explicit counterexample. This specifies how accurately a physical device would need to combine these paths. The model assumes that the paths and their power are available.

## Can a pump close to collapse do the job?

A small signal might determine the fate of a large pulse. There are two ways this could mislead us. A small error in the pump can imitate a bit, and an excessively strong pump can start with the outward light rays already converging.

* **Test the output shape.** None of the [36 two-port comparisons](docs/Diagnostics.md) from the pump experiment came close to the required signed interaction in the direction of a fresh child pulse.
* **Check the starting geometry.** In [55 isolated-pump constraint solves](docs/StrongPump.md) across five grids, the estimated outward expansion bound is negative at strength 30,000. Accounting for the angular distribution also rules out 10,000 under the same numerical criterion. This is a conservative reason to exclude that launch. The two future expansions have opposite signs on this sphere. We have not located the collapse threshold.
* **Measure a usable range.** The [research protocol](docs/Critical.md) requires regular dispersal, both receivers, radiation carrying separate history, and two actual downstream gates at the same setting. If the entire response depends on just one additive control, a pump error as large as one bit’s contribution can make 01 and 11 identical regardless of gain.

## Run the research SDK

Use Python 3.10 or later. The following examples run from this checkout with the standard library. Install the package for other projects with `python3 -m pip install .`. For the spectral relay, install NumPy as well with `python3 -m pip install '.[relay]'`.

~~~bash
python3 -m examples.parametric
python3 -m examples.pumped
python3 -m examples.coherent
python3 -m examples.screen
~~~

| API | What you can test |
|---|---|
| [gravity_computer.relay](docs/RelayTest.md) | Integrate a normal mask and propagate sampled spectra to two children using NumPy |
| [gravity_computer.vertex](docs/Resonance.md) | Apply the normalized two-helicity tensor to four complex incident fields |
| [gravity_computer.arms](docs/Arms.md) | Compile a NAND step and test per-path amplitude and phase errors |
| [gravity_computer.bridge](docs/Bridge.md) | Schedule amplification and count the private bridges needed at each terminal |
| [gravity_computer.occupation](docs/Occupation.md) | Restore two scalar occupation tracks and compute the sharp input-error bound |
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

## What happens when we supply extra energy?

Imagine a third wave carrying enough energy to power both outputs. Give it exactly the same shape on every input. Can the collision direct that energy into the correct answer?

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

## Two receivers can read NAND

Here is the trick. Imagine two microphones tuned to the same note. Arrange for neither incoming wave to play that note on its own to first order. Their interaction can still produce it. Put back a tiny, controlled amount of the note in each input. Now the receivers hear both the product of the two bits and a small contribution from each.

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

## Try the programmable circuit

From the repository root, use Python 3.10 or later. These commands need only the standard library.

```bash
python3 -m examples.add 5 3
python3 -m examples.cascade
python3 -m examples.half_adder
python3 -m examples.scaling
python3 -m unittest discover -s tests -v
```

The first program computes `101 + 011 = 1000`. It uses 53 NAND gates and charges for 42 input pulses, including repeated launches. The next program tries all 16 ways to supply a gate and its two children. Each child receives the actual pair of amplitudes from its parent. The simulator never reads a bit to reconstruct an internal wire.

```python
from gravity_computer import cascade, encode, nand

a = encode(1, gain=0.93, leak=-0.02)
b = encode(0)
root = nand(a, b, k=8)
print(root.left.read(), root.right.read())   # 1 1
print(root.reverse())                       # recover both signed input pairs

run = cascade(a, b, encode(1), encode(0), k=8)
print(run.read("left"), run.read("right"))   # 0 1
print(run.audit())                          # 2.1153 in, 2.0528 history, 0.0625 out
assert run.recover()["a"].close_to(a)
```

Here the parent computes NAND of 1 and 0. Both children receive 1. The left child also gets 1, so its answer is 0. The right child also gets 0, so its answer is 1. The children each have a spare output. The energy total includes both.

## Where does the past go?

For bits a, b, NAND gives y = 1 − ab. Three different histories give the same answer.

| Inputs | Left copy | Right copy | One possible record |
|---|---:|---:|---|
| 00 | 1 | 1 | A |
| 01 | 1 | 1 | B |
| 10 | 1 | 1 | C |
| 11 | 0 | 0 | A |

If the full evolution is reversible, the identical copies cannot tell us which of the first three rows happened. At least three distinguishable record states are necessary. The table proves three suffice given the answer. One extra binary digit cannot do it. The simulator keeps more information so that it can also recover small analog errors.

## How the programmable gate works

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

## Can we keep computing with a finite supply?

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

## A localized collision in three dimensions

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

## A separate plane-wave experiment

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

## Could the record escape in another direction?

We can prescribe finite-energy radiation in disjoint angular regions. Send one copy into a pair of opposite cones, the second into another pair, and the record into the remaining pair. For unit inputs at k = 8 the three allocations are 1/8, 1/8, 7/4. Opposite cones balance momentum.

The [radiation experiment](docs/Radiation.md) checks the budget direction by direction. A second construction checks integrated constraints on the far field. Neither evolves an incoming localized wave into the specified outgoing beams. In particular a single outgoing beam has a different angular shape from the required next input.

There is a catch. This prescription already illuminates the history cones on the way in. Suppose they instead start dark, with an empty strip separating them from the beams. Under [matched vacuum boundary conditions](docs/Angular.md) an exactly dark strip prevents any net transfer into those cones. Allowing some radiation in the strip gives the necessary bound

<p align="center"><img src="docs/equations/7abd8cde52e88c0aeaa7.png" alt="TE_(strip)≥0.0108972E_(history)^(2)." width="262"></p>

Here the duration bound applies to each direction in the strip. At 8× compression with unit strip duration, putting 1.75 units in the history cones requires at least another 0.03337 units in the strip. The budget was already exhausted. Other routes, including history at different times or in previously illuminated directions, remain possible. Run `python3 experiments/radiation/collar.py` to check the constants.

**What would change the answer?** Evolve the full localized data through the first gate and its two children. Show that one fixed geometry routes the record away and gives both children complete, reusable inputs. Change the record at fixed signal and check that neither child is affected. Remove the signal and check that the children lose the necessary information. Account for finite total energy and a specified external detector.

## Reproduce the research checks

Use Python 3.10 or newer with NumPy and SciPy, a C++17 compiler, Bash and Lean 4.34.1. The examples need no compiler. The full check uses temporary build files. It needs no external datasets.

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

The standard-library suite checks 530 statements across 46 files. The [Mathlib package](docs/Proof.md) checks 29 more, for **559** in total. Every local theorem has an axiom report. There are no admitted proofs or custom axioms. The external three-body approximation is an explicit premise. The mixed Einstein calculation, Fourier estimates, interval programs, numerical evolutions and physical realization are outside these proofs. All 195 unit tests run in the CPU suite.

To rebuild the paper with a full TeX Live installation, run `cd paper` and run `pdflatex GravityComputer.tex` twice. The [source](paper/GravityComputer.tex) uses four external figures. Rebuild them from the archived data with Matplotlib using the [pump plot](tools/critical_plot.py), the [causal plot](tools/adaptive_plot.py), the [delayed-pump plot](tools/delay_plot.py) and the [optical switch plot](tools/switch_plot.py).

Equations use ordinary text and local high-resolution images so readers can see them without a math renderer. Run `python3 tools/math_pages.py` to check all pages against their [editable sources](tools/math-source). See the [rebuild instructions](docs/Reproduction.md#equations-on-github).

## License

The code and formal proofs use the [MIT license](LICENSE). The paper, including its TeX source and original figures, uses [CC BY 4.0](paper/LICENSE.md).

[source]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L134-L156
[restore]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17896-L17901
