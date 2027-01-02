# Can the wheel lose the beam and still read a bit?

A wheel that writes a one turns through 22.5 degrees. A mirror on the wheel turns its reflected ray through 45 degrees. Even 5 cm from the mirror the spot moves 5 cm, far beyond a 6 mm detector. The signal we want to read near the middle of this sweep moves the spot by less than a micrometre.

There is a useful separation in time. The wheel acts as a gravitational source at the ends of its travel. It only has to read near the middle. Give the sensor a chance to forget a wrong reading before it has to write.

[Try the two spots](../examples/handoff.html) · [Numerical record](../results/readout.txt) · [Run the tests](Reproduction.md)

## What the two mirrors measure

A gravitational torque twists a wheel against a spring. The motor also turns the supporting frame slightly. A spherical reference hanging above the wheel feels the same base rotation. Match its angular response to that of the wheel. Subtracting the two angles cancels this motion. The [mechanical calculation](Yaw.md) bounds the mismatch and gives the torque from all the moving masses.

Use two separate beams. A mirror on each suspension sends its beam to a split photodiode attached to the frame. Keep the detectors and subtraction local to the receiver. Light leaking to a neighboring receiver could itself carry the bit.

~~~text
wheel mirror  →  left | right  →  right minus left  ──┐
                                                       subtract → limit → track → hold → motor
sphere mirror →  left | right  →  right minus left  ──┘
~~~

At each mirror let the angle from neutral be α. The detector normal follows the nominal reflected ray and the mirror pivots at the spot. Model the received intensity as a fixed circular Gaussian of 1/e² radius w = 1 mm, translated horizontally by 50 mm tan(2α). This is a model of the image at the detector. Oblique projection, beam walk on the mirror, changes of focus and motion of the detector mount require calibration.

Measure position in units of w. Write u = 50 tan(2α) and p(x) = √(2/π) exp(−2x²). The square detector has half-width 3 and a dead strip of half-width g = 0.01. Integrating vertically gives A = erf(3√2). The normalized horizontal difference is

    C(α) = A ∫[g,3] [p(x−u) − p(x+u)] dx.

Normalize by the incident power measured at calibration. Dividing by the remaining light would magnify noise as the spot leaves the detector. With wheel angle θ, reference angle r and fractional gain errors ε,η, the electrical target is

    T = clip(12500 [(1+ε) C(θ) − (1+η) C(r)], −20, 20).

The stored voltage h is in units of 51.7 mV. While sensing, 0.1 h′ = T + e − h with |e| ≤ 0.2. Time is in units of 47.9583 s. At the end of sensing, switch to the feedback target 16 tanh(h+δ), |δ| ≤ 0.1. No digital sign test drives the motor.

## A margin that survives a dark interval

The [thermal and mechanical guards](Thermal.md) allow the following worst case in the final 47.96 s of each read. The signed difference is at least 0.675 times 9.723 µrad, or 6.563025 µrad, after the allocated measurement error. Both effective angles must stay within 700 µrad. The forced wheel bound is 679 µrad plus 1 µrad of free motion. The reference has at most 450 + 0.155 µrad of forced motion plus 1 + 0.729225 µrad of free motion by the two thermal guards. Room remains for the 0.19446 µrad differential measurement allowance if applied to one angle. The model requires a separate bound on any common optical offset.

Differentiate the integral at its edges. With u′ = 100 sec²(2α),

    C′ = A u′ [p(g−u) + p(g+u) − p(3−u) − p(3+u)].

Here |u| < 0.0701. Pair the inner exponentials using cosh ≥ 1 and exp(−x) ≥ 1−x for x ≥ 0. Each outer exponential is below 10⁻⁶. The [rational check](../experiments/readout.py) gives 157 < C′ < 160 per radian and hence |C| ≤ 0.112. The mean value theorem with independent channel errors up to 20 parts per million gives a lower bound on the signed drive including e,

    G = 12500 [157 × 6.563025 × 10⁻⁶ − 2 × 0.00002 × 0.112] − 0.2.

Clipping cannot reduce the signed drive below G, since G < 19.8. Earlier, even a completely wrong reading leaves signed h ≥ −21 if the amplifier stays limited and recovers without delay. After ten electrical time constants,

    signed h ≥ G − (21+G) exp(−10) > 12.62.

At signed h = 10 the hold circuit drives inward. The command error then stays below 10⁻⁸ rad as in the thermal analysis. This substitutes a finite detector for the ideal angle sensor in that argument. It leaves the mechanical force, temperature and disturbance assumptions in place.

## A test before suspending any masses

1. Put two steering mirrors on a common rotation stage. Send 10 µW at 1064 nm to each detector. Use beam stops for the full sweep, enclose the infrared path and verify power and alignment with appropriate instrumentation. Measure spot size, diode gaps, dark current, drift and cross illumination. Reverse the sign of a calibrated 6.563025 µrad differential twist while sweeping the common angle. Use only settings with both angles inside ±700 µrad.
2. At 0.8 A/W each channel supplies up to 8 µA. Subtract the balanced currents **before** applying the effective 80.78 MΩ gain. Limit the target to ±1.034 V. A buffered 1 MΩ and 4.8 µF stage approximates the track time. Test recovery from both rails and a dark input. Check signed h after the full interval and record the raw currents. The 0.2 error budget corresponds to 128 pA or about 10 nm of relative centering near zero if entirely spent on one error. Channel scale matching alone cannot guarantee it.
3. Set θ = 440 µrad and r = 433.436975 µrad. The predicted target is +13.039. Lower the wheel gain by 1% and raise the reference gain by 1%. Expect **−4.358** from the same physical angles. A wrong sign at calibrated gain, delayed recovery or unexplained common response defeats this design. The deliberately biased test is a calibration check, separate from a trajectory of the suspended device.
4. Measure noise over the full clock. Independent shot currents with one-sided density 2eI each and filter bandwidth 1/(4 × 4.796 s) give about 0.00081 rms in h at full power. This leaves drift, finite amplifier recovery, diode imbalance, vibration and excess laser noise to measure. A 10 µW reflection at a 10 µm lever can apply up to 6.7 × 10⁻¹⁹ N m. Balance the mirrors and remeasure the reference inertia and stray torques with illumination alternated.

Budget roughly USD 1,000–4,000 for a shared laser and optics, two large split detectors, current electronics and mounts, assuming a suitable calibrated angular stage, digitizer and safety infrastructure are available. This is a planning allowance without quotations. Fourteen beams consume about 1.83 J per seven-wheel word, excluding electronics. Test [gravity attribution](Controls.md) only after qualifying the readout.

**Numerical check.** Direct quadrature agrees with the error function calculation to within 2 × 10⁻¹³ on 201 samples. Using the two currents throughout the moving-frame model gives 80 correct writes. The largest change on halving the step from 1/4 to 1/8 is 1.48 × 10⁻⁷ rad. Removing gravity spoils 36 writes. Even 3% opposing gain errors pass this particular deterministic trajectory. The injected tilt finds a failure the truth table misses. These simulations omit random forces. The whole-window margin is conditional on the stated guards. No optical or gravitational measurement has been made.

A way to distinguish gain errors from a real twist is to [exchange the two optical paths](BeamSwap.md). The comparison only helps if each detector stays stable during the exchange and the electronics preserve both raw currents until subtraction.

If the power follows the beam, [compare four currents at once](CrossRead.md). This avoids switching the optical paths and makes the two half gains on each detector critical.
