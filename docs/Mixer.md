# Bench test for two phase conjugations

A real multiplier driven at twice the carrier frequency can conjugate the phase of a sinusoid. Two stages should return its original phase slope. A third harmonic from the first stage can mix back into the carrier in the second stage. The proposed measurement tests that failure mechanism with ordinary electronics. The gravitational calculation in [Cubic](Cubic.md) uses two independent radiation pumps per interaction. This analog supplies their combined phase from a generator. It tests neither Einstein dynamics nor pump depletion.

## Build one branch first

~~~text
1 V peak seed at f ──> multiplier ──> four buffered RC sections ──> parent
                           ↑                                        │
                   5 V peak at 2f                           ┌────────┴────────┐
                                                       same mixer       same mixer
                                                       local 2f         local 2f
                                                           ↓                ↓
                                                       left port        right port
~~~

Use the [AD633 transfer law](https://www.analog.com/media/en/technical-documentation/data-sheets/AD633.pdf) W = XY/(10 V). Ground negative inputs and Z. Feed the seed or buffered parent into X and the local pump into Y. Keep the source and pump locked to a common clock. Use current-limited ±15 V rails, local 100 nF bypass per supply pin, 10 µF bulk per rail, a common analog ground and high-impedance probes. Use one quad [OPA4197](https://www.ti.com/lit/ds/symlink/opa4197.pdf) per branch. Each section has 10 kΩ in series, 15.9 nF to ground and a noninverting gain of two using matched 10 kΩ resistors. The next RC is driven by that amplifier. Use measured 1% film capacitors and 0.1% resistors. Set f near 1/(2πRC) ≈ 1001 Hz. A buffered parent drives both child multipliers.

One multiplier plus four gain stages is sufficient to observe phase reversal. A pair tests phase return. Three branches test loading and independent phase controls. Allow USD 40–100 for one branch or USD 100–250 for three, excluding instruments, labor and shipping. At typical 4 mA per multiplier and 1 mA per amplifier, the three branches use about 0.72 W before loads and supply losses. Record both rail currents and generator power. Fourteen cycles per reading correspond to roughly 10 mJ of board quiescent energy and about 71 readings per second. These are planning estimates.

## An unwanted path with a measurable signature

Let x denote the complex peak phasor at f and p = exp(iθ)/4 for the pump. At harmonic m the four sections together have Hₘ = [2/(1+im)]⁴ at nominal tuning. The parent has fundamental A = H₁ p conjugate(x) and third harmonic B = H₃ p x. Each child with pump q has

    output at f = H₁ [ q conjugate(A) + conjugate(q) B ].

The second term has magnitude 4% of the first. Changing the child pump phase by π/2 reverses their relative sign. Both paths have the same phase slope with respect to the seed. Measuring only that slope would miss the error.

For seed phase 0.4 rad and pump phases 0, 0, π/2, the ideal parent is 1 V peak at 2.742 rad. The left and right ports are 0.9895 V at 0.361 rad and 1.0119 V at 2.009 rad. [Time integration](../experiments/resonance/mixer.py) and frequency mixing agree to within 0.5 µV in the [finest ideal run](../results/mixer.txt). No circuit measurements have been made.

## Calibration and rejection tests

1. Measure actual frequency responses at f, 2f and 3f, multiplier offsets, feedthrough and both loads separately. Log temperatures and supply currents. Use coherent digitization at ≥100 kS/s per channel, average repeated integer periods and check an undriven channel for pickup. The 300 K RC thermal scale is about 0.51 µV per capacitor. A typical 90 µV RMS multiplier noise over 10 Hz to 10 kHz would be at most 1.44 mV at the output of an isolated ideal filter with maximum gain 16. This omits amplifier and generator noise. Measure the actual spectrum and offsets.
2. Verify the parent at both f and 3f. Require a repeatability of 2 mV in complex phasor components before testing the 40 mV path. Data-sheet total-error allowances alone cannot guarantee this. Replace the parent with a clean same-amplitude single tone and rerun as a control.
3. Sweep one local pump through 16 phases with the other fixed. Fit coefficients of exp(iθ) and exp(−iθ). Reject the calibrated mixing model at that operating point if the reverse coefficient differs by more than 5 mV from the prediction using measured transfers or persists above 5 mV with a clean replacement. Log changes at the parent and idle sibling. A shift above 5 mV rejects independence at those loads.
4. Sweep the seed ±10% and check the two outputs. The linear dependence is predicted to retain fractional errors. A flattened slope calls for saturation and distortion checks. There is no restoration mechanism in this experiment.
