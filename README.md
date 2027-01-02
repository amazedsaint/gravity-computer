# Gravity Computer

**Can one gravitational source drive two gates that become the same kind of source?**

A NAND gate returns 0 when both inputs are 1 and returns 1 otherwise. A computer needs more than a correct reading. Each answer must travel to two more gates and work as an input to both.

[Start with one example](docs/Guide.md) · [Read the paper](paper/GravityComputer.pdf) · [Explore all experiments](Research.md) · [Reproduce the results](docs/Reproduction.md)

## Can the carry travel without a wire?

**A simulated line of 35 wheels added two four-bit numbers and an incoming carry.** Each stage uses the last moving mass of its neighbor as its input. The final positions also identify the original operands. In the settled model, removing one gravitational interaction spoiled 256 of 512 sums. Local electrical supplies, optical sensing and a fixed clock are essential. The physical apparatus remains unbuilt.

[Run the four-bit adder](examples/carry.html) · [Derive the circuit and its power requirements](docs/Carry.md) · [Inspect every input](results/carry.csv) · [Check the discrete proofs](formal/Carry.lean)

A [supported optical mirror](docs/Bar.md) can reduce the disturbance from a pulsed gravitational source. The same elastic support reverses the response to a light pulse after ten microseconds in the modeled device. This limits its use as a receiver.

## Can turning a wave make two copies?

A series of [differently oriented gravitational converters](docs/Action.md) can change frequency and concentrate a beam. In a linear, lossless model with positive wave action and fixed pumps, each converter preserves the total distinguishability measured in that norm. Two independent receivers can each get at most 70.71% of the incident difference if they share it equally. The [gain calculation](results/action.txt) quantifies what a phase-sensitive interaction would have to add.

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

Seven simulated balances made 80 correct writes across all 16 input words. Removing all intersite forces caused 36 wrong writes. The first bench test would look for a 12.3 µrad swing while checking for stray forces. No apparatus has been tested. The four-bit adder is a Boolean replay of the schedule.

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

## Can gravity change a phase enough to read NAND?

**Yes in a prescribed null-matter spacetime with externally supplied probes and optical combiners.** Two independently supplied triplets of paths register NAND for control levels with 5% errors. At 1064 nm and radii from 1 to 4 m, one active control needs 7.74 × 10³⁶ J in this model. Two different ports represent true. We have no physical process that feeds those modes back as fresh control pulses.

[Try all four words](examples/phase.html) · [Read the phase and energy calculation](docs/PhaseReadout.md) · [Check the tensor equations](experiments/resonance/spin_pp.py)

In vacuum, bringing directions closer as the spectral width shrinks gives two selected cubic responses whose normalized amplitudes stay bounded away from zero. The [near-forward estimate](docs/Forward.md) identifies a phase interaction. It leaves net amplification and finite-amplitude evolution unresolved.

## Can we correct amplitude without introducing ringing?

A two-multiplier electrical model reduces a 10% amplitude error to less than 0.56% in 500 µs with a held drive, explicit reset and a bounded feedback delay. Equal time constants allow overshoot. A separate contraction estimate controls internal perturbations. The vacuum calculation has no demonstrated equivalent.

[Try the switching controls](examples/settling.html) · [Read the stability proof](docs/Settling.md) · [Check the simulated responses](results/settling.txt)

## Can two receivers keep the same frequency?

**Yes for two selected weak radiation terms.** A signal and two pumps generate a shared gravitational field. Two pairs of local pumps interact with it at separate locations. The two outgoing terms return to the original central frequency and preserve the sign of the input phase dependence. They are fifth order in incident amplitude.

The optimal response at fixed energy scales as the fourth power of spectral radius for this geometry. Even with a free incoming link, matching its amplitude at both receivers at 900 Hz and radius 0.001 requires at least 2.30 × 10⁵⁴ J in the four local pumps for the cubic terms. The calculation leaves the nonlinear energy transfer, logic and restoration open.

[Explore diffraction](examples/cubic.html) · [Read the scattering calculation](docs/Cubic.md) · [Check the uniform bound](docs/CubicBound.md) · [Try an electronic phase test](docs/Mixer.md)

## Can a better pulse shape supply the missing gain?

At fixed incident energy, narrower beams in momentum space spread out in space and time. For the selected seven-input response the best achievable amplitude scales as the **seventh power of spectral radius** as the radius shrinks. The proof allows arbitrary pulse shapes, polarizations and delays in the specified bands. Two receivers can attain this scaling simultaneously.

At a 900 Hz reference frequency and dimensionless radius 0.001, matching the signal amplitude at both outputs would require at least **2.28 × 10⁵¹ J** in nine auxiliary waves in this formal channel. This is a necessary energy floor for one perturbative coefficient. Whether the nonlinear spacetime could transmit or amplify the signal is open.

At wider bandwidth a competing group of three waves can also satisfy the radiation condition. The [cone calculation](docs/EnergyBounds.md#where-does-a-competing-route-open) locates the first such threshold between radii 0.0120 and 0.0123. Both tensor polarizations couple at a specified outgoing state. The finite-pulse strength remains open.

[Try the energy calculator](examples/energy.html) · [Read the proof](docs/EnergyBounds.md) · [Check the integer bounds](results/energy.txt)

## Can the same wave reach two receiving interactions?

**Two weak responses are possible in vacuum perturbation theory.** Four finite-energy packets produce radiation. Two groups of three fresh packets interact with that same field. Each group produces a distinct outgoing band. The calculation retains the full set of terms involving the seven inputs to each response.

The signal weakens with distance. Scaling every incident amplitude by one half cuts each seventh-order term by a factor of 128. For the specified narrow spectra, the four-input child channel has a spectral gain below 10⁻¹³ at unit pump normalization. This leaves amplification, restoration and control of the nonlinear error unresolved.

[Explore the two bands](examples/radiation_lab.html) · [Check the proof and physical scale](docs/FinitePackets.md) · [Read the measurements from the calculation](results/packet.txt)

## Can one gate send its carrier to the next?

**One gravitational carrier can reach one input of an identical gate in a plane-wave model. A finite, reusable gravitational NAND remains open.** The carrier is the rapid oscillation under the signal. Delivering it is one part of the task. In the spectral NAND design a parent must deliver a complete signal to four inputs at each of two child gates, preserve the input history and pay for amplification.

| Test | What the calculation establishes | What still fails or remains open |
|---|---|---|
| Tilt a row of gates | Two orientations let the output carrier reach a high-frequency input of the next gate. | Each crossing still needs three other inputs and a physical mechanism to emit a new field. |
| Alternate the pulse signs | Transverse ray errors stay bounded. Gaussian envelopes diffract through a focus in a scalar model. | The calculation prescribes the carrier change at each crossing. The envelope has no net gain. |
| Give the beam finite width | A fixed nonzero shift in momentum cannot exactly match every component of a square-integrable incident spectrum. | Finite interactions and pumps with a range of momenta may evade the obstruction. |
| Reverse the second wave | Two parts of a broad front reach separate receivers. | A missing spacetime boundary can influence both receivers. Initial data on the parent side do not determine their readings. |

[Change the angle](examples/axis_lab.html) · [Check the derivations](docs/Reversal.md) · [Inspect the evidence and open dependencies](docs/Program.md)

## What can be built on a bench?

A [two-multiplier feedback circuit](docs/Tabletop.md) tests whether the voltage response 2f/(1+f²) corrects small level errors. Its estimated parts cost is USD 55–145 excluding instruments. With an extra multiplier per gate, three simulated gates settle correctly across all 256 transitions between four-bit input words. A [SPICE model](examples/tabletop.cir) tests loading. This is a proposal for an electronic analog. No bench data or gravitational amplification is claimed.

## Can gravity change the pitch of a signal?

Imagine four beams that start at the same frequency. For the crossing with shape parameter 1/2, two must arrive one third higher and two must arrive one sixth lower. A passing gravitational wave can bend the beams and change the frequencies that a stationary observer measures.

**Two pulse settings give exactly those shifts in a vacuum plane-wave model.** Focusing increases the local field amplitude by 12.47%. The beams must arrive from different directions and start at different times for these settings. One output from an aligned gate carries the wrong momentum to feed any of the four paths directly.

[Open the conversion lab](examples/conversion_lab.html) · [See the measurements](docs/Conversion.md) · [Repeat the sweep on a CPU](docs/Conversion.md#with-a-cpu) · [Check the proof](docs/TransportProof.md)

Download the lab and open it in a browser. Compare a 16-cycle burst with a 64-cycle burst. The central frequency stays right in both. The longer burst drifts far enough in phase to miss the target.

## What works today?

| Question | Result | Evidence |
|---|---|---|
| Can a local vacuum interaction preserve polarization? | Yes, for a specific four-wave crossing. | [Derivation](docs/Resonance.md) and [polarization lab](examples/polarization.html) |
| Can two child gates use the same answer? | Both children pass all 4,096 sampled patterns when we supply the paths, gain and references. | [Relay lab](examples/relay_lab.html) and [tests](docs/RelayTest.md) |
| Can a changing gravitational field supply the frequencies? | Yes for four prepared probes on a prescribed background. The measured gain comes from concentrating the field. | [Frequency and timing](docs/ConversionProof.md) and [detector response](docs/SpinTransport.md) |
| Has a finite gravitational system delivered two reusable answers? | This remains open. The localized tests can read NAND but fail the reuse test. | [Receiver evidence](docs/PairVerdict.md) and [amplification limits](docs/Bridge.md) |
| Is there a mathematical example of restoration? | Yes in a reversible reference model and in specified optical field equations. | [Circuit](Research.md#try-the-programmable-circuit) and [optical proof](docs/Proof.md) |

The [comparison with the December 31 OpenAI manuscripts](docs/Sources.md) explains how their internal restoration rules relate to the different task of delivering a field to another gate.

## Run the SDK

From the source directory, try the reversible circuit with Python 3.10 or later.

~~~sh
python3 -m examples.add 5 3
~~~

The circuit adds 5 and 3 using 53 NAND gates. To measure frequency conversion, install the numerical dependencies with `python3 -m pip install '.[transport]'` and run the following in Python.

~~~python
from gravity_computer.transport import CONTROLS, propagate, score

wave = propagate(*CONTROLS[0], steps=1024)
print(wave.ratio)             # [1.33333333 0.83333333]
print(round(wave.gain, 5))    # 1.12468
for cycles in (16, 32, 64):
    errors = score(wave, wave, cycles)
    print(cycles, f"{max(errors):.2%}")
~~~

The worst errors are 0.38%, 1.48% and 5.87%. The reference includes the predicted focusing gain. Comparing to an unchanged unit amplitude gives over 12% error even at 16 cycles.

[SDK and circuit examples](Research.md#run-the-research-sdk) · [Proof reports](results/verification.txt) · [Real analysis proofs](results/optical_proof.txt) · [Paper source](paper/GravityComputer.tex)

## License

The code and proofs use the [MIT license](LICENSE). The paper, its source and original figures use [CC BY 4.0](paper/LICENSE.md).
