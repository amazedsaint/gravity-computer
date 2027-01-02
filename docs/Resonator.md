# Which physical mechanism could act as the restorer?

A useful restorer sends nearby inputs toward a standard level. For R(f) = 2f/(1+f²), the slopes vanish at ±1. Also R(f) = R(1/f) for nonzero f. A physical device can use both facts if its input controls f and its output can control the next device in exactly the same units.

| Mechanism | What physics supplies | Hardest missing link |
|---|---|---|
| [Schwarzschild scattering](Parity.md) | Exact R of scaled frequency in a gravitational phase observable | Very little power returns near the maximum. Frequency does not depend on signal amplitude. |
| Powered cavity with moving mirrors | Exact R of normalized detuning in a single-mode model. Optical force changes the next detuning. | Thermal noise, self-force balance and a gravitational input link |
| [Three-wave optical mixing](Parametric.md) | Material pump transfers energy to signed waves with restoration in a finite model | Phase matching, fabrication and coupling to gravitational modes |
| Lens close to a caustic | Large local intensity variation when a focus moves | Finite-aperture gain in two modes, diffraction and a signal-driven lens |
| [Near-critical collapse](PairVerdict.md) | A sensitive threshold in a dynamical spacetime | Accessible outputs on both sides, history and repeatable reset |
| Rotating scatterer | Superradiance can draw rotational energy in selected modes | Controlled gain, saturation, pump depletion and stability across repeated passages |

**The powered cavity is the most direct laboratory test of a naturally occurring rational response.** It is an optomechanical analog. The calculation below uses no gravitational interaction. A hybrid would require the gravity signal itself to supply a quantified change of detuning or force.

[Change a gate input](../examples/resonator.html) · [Model](../gravity_computer/resonator.py) · [Numerical record](../results/resonator_gate.txt)

## How a phase becomes a force

Let γ be the amplitude decay rate and Δ the drive frequency minus resonance frequency in radians per second. A lossless one-sided cavity with incident amplitude s obeys the single-mode input-output equations. Rotate the reflected field by a constant π phase. With a normalized intracavity amplitude a,

    da/dt = γ[1−(1−if)a],     f = Δ/γ,      r = 2a−1 .
    At equilibrium r = (1+if)/(1−if).

See [Aspelmeyer, Kippenberg and Marquardt, Eqs. 5–9 and Sec. III A](https://arxiv.org/abs/1303.0733). The reflected steady power alone is constant. Combine the field with an equal incident-power reference in quadrature using a balanced coupler. The power fractions are |r±i|²/4. Their difference is Im r = R(f). No detector or numerical evaluation is needed in the signal path.

Make the detuning mechanical. For length L, resonant angular frequency Ω and displacement X, take Δ = ΩX/L in the small-motion model. One detuning unit is X₀ = Lγ/Ω. A critically damped mechanical mode has stiffness K and resonance frequency ωₘ. Mount identical cavities on opposite sides with detunings ±X/X₀. With matched real drives and conjugate initial amplitudes their fields stay conjugate for every real motion. The two intracavity forces cancel under equal and opposite frequency pulls. Read both with references, swapping the signs on the second pair. Each cavity and each reference takes P/4 of the optical input. Use distinct force spots with equal mechanical leverage so powers add without interference.

Direct the two groups of beams onto opposing perfect reflectors on the next mechanical coordinate. Each photon reverses its normal momentum. The net force is 2P Im r/c. The outgoing beams must be removed to avoid feedback. Isolation, alignment and loading are assumptions, as are linear frequency pull and equal radiation force coefficients. The equilibrium force describes a stationary target. The dynamical model neglects motion corrections of order speed/c and propagation delays.

## A gate and two live children in the reduced model

Take true as +1 and false as −1. Each signal is the power difference divided by its nominal total power. Use pump P = c K X₀/√3 per transducer. The final stage divides both rails equally at fixed splitters. Each child receives total P/2 from the parent at equilibrium, so its force in K X₀ units is the parent's normalized output divided by √3. Reverse the rail orientation for subtraction. A constant full-positive P/2 beam supplies the bias. Send the first stage's full output to the second stage.

~~~text
 a + b and fixed bias  →  moving cavity pair  →  moving cavity pair
                           full optical link      split both rails
                                                   ↙             ↘
                                             child with u    child with v
~~~

Writing x and y for the two displacements in X₀ units, the static equations are

    x = (1−a−b)/√3,     y = 2 R(x)/√3,     output = R(y).

At 00, x = √3. At 01 and 10, x = 1/√3. At 11, x = −1/√3. The reciprocal inputs yield the same signed response. The second stage receives exactly ±1 and sets both first derivatives of the final output to zero. The [Lean file](../formal/Resonator.lean) checks the algebra of the quadrature, reciprocal response and stationary point.

For input errors at most 0.05 and independent additive errors at most 0.01 on x, y and the output, the final error stays below 0.014. To verify, enclose |x| between (m−0.1)/√3−0.01 and (m+0.1)/√3+0.01 with m = 1 or 3. These intervals lie on opposite sides of one. Take the two endpoint values of R, scale by 2/√3 and widen by 0.01. On the resulting positive interval the smaller endpoint response bounds the output magnitude below before the final error. The [rational calculation](../experiments/resonance/resonator_gate.py) rounds √3 outward. Induction closes for finite acyclic networks after settling if the same local error bounds hold at each node. This gives no uniform finite clock rate for unbounded depth.

For dynamics let τ = ωₘt. Integrate x″+2x′+x = drive and the analogous y equation together with all cavity fields. During startup the signed drive comes from 2 Im a, normalized by nominal pump, even while the rail sum changes. The [ODE experiment](../results/resonator_gate.txt) starts all six mechanical coordinates and cavity amplitudes from zero and drives both children with the actual parent fields. At γ/ωₘ = 10 it tests all 16 settings of a,b,u,v. At τ = 6 the largest child error exceeds 0.20. At 16 it is below 0.000026. At 32 two tolerances both give errors below 2 × 10⁻⁹. These are numerical observations restricted to balanced, lossless dynamics. No amplitude reset occurs between parent and children.

## Try to break the hardware assumption

Choose L = 1 cm, wavelength 1064 nm, γ/(2π) = 1 MHz, ωₘ/(2π) = 100 kHz and K = 1 N/m. The mechanical mass is 2.53 × 10⁻¹² kg. A mode of this mass with the specified mirror layout is an engineering assumption.

| Quantity | Estimate |
|---|---:|
| X₀ and force K X₀ | 35.49 pm and 35.49 pN |
| Pump P including both references | 6.14 mW |
| Optical supply per gate with bias, 2.5 P | 15.36 mW |
| Duration for τ = 32 | 50.9 µs |
| Three gates during this interval | 2.35 µJ, excluding inputs, losses and cooling |
| RMS equilibrium motion / X₀ at 300 K, 4 K, 1 mK | 1.81, 0.209, 0.00331 |

Equipartition gives RMS motion √(kBT/K). This is an instantaneous classical noise scale, not a probability bound on output errors. At room temperature the example fails the detuning budget. With other parameters fixed even a one-sigma 0.01 margin needs a mode temperature below about 9.1 mK. Milliwatt drives make optical heating a serious concern.

A second failure is force imbalance. On resonance the stored energy per cavity is 2(P/4)/γ. Dividing by L gives an individual internal force 1377 times K X₀. An uncompensated fractional imbalance of 10⁻⁵ already shifts the force by about 0.0138 units at resonance. A 0.01 allowance would require a residual below about 7.3 parts per million there. Symmetry in a noiseless ODE provides no such experimental guarantee. Shot noise, mechanical cross coupling, absorption, the stability of unbalanced motion and the memory stored in dissipative baths all need tests. The discarded optical modes and bath retain information absent from the NAND power. No reversible history recovery is demonstrated.

## Can a pulse shorter than a mechanical period drive this architecture?

The [pulsed model](Impulse.md) uses both the displacement and velocity left by an incident force pulse. It bounds the time-integrated output with independent cavity offsets and a fixed repetition interval. Its linewidth, energy supply and thermal budget are specified separately. It also identifies direct tidal motion as a risk for mechanical receivers close to the gravitational source.

## A small test before building mechanics

At 10 kHz a resistor and capacitor implement the same phase relation in a buffered first-order all-pass section. Its transfer is (1−iωRC)/(1+iωRC). Swap the reference sign for the desired quadrature. With C = 10 nF, tune R through 0.919, 1.592 and 2.757 kΩ to reach 1/√3, 1 and √3. Use a common-clock quadrature reference and two normalized sum and difference amplifiers. Use 0.1% ratios and buffers with at least 10 MHz gain bandwidth. Budget USD 20–60 for the board and passives excluding instruments. Fit both output powers over 100 cycles with a scope at ≥1 MS/s. Hold gains fixed throughout the sweep. Reject if the two reciprocal settings differ by over 0.01 in normalized difference or the peak misses unity by over 0.01. Disconnect the reference and verify that the power difference vanishes. This tests only the transfer curve.

Next, send a real modulated optical beam through one cavity and measure the phase difference and calibrated force on a separate reflector. Test the residual force from opposing pumps with a dark input. A passive phase response alone cannot validate the mechanical link.
