# How closely must two shutters agree?

Give a mirror a small positive lead over a reference mirror. Each reflected spot lands on a split photodiode. When the right halves open late, a burst of light can reach the left halves alone. Repeat this every time the instrument reads the mirrors and the error survives even a very slow voltage filter.

A 2 ms exposure with **0.8 µs of skew** limits the relative imbalance from arbitrary 2% illumination changes to **8.163199 parts per million** for ideal boxes. At 100 µs of skew the same instrument can report the opposite sign. This is a prediction for an optical bench. It does not establish which force turned a mirror.

[Move the shutters](../examples/diffraction.html) · [Reproduce the calculation](../experiments/shutter.py) · [Numerical record](../results/shutter.txt)

## Measure the overlap

Represent each half's sensitivity to light by a nonnegative time kernel of integral one. Let D be their total variation distance, half the integral of the absolute difference. The common part has area 1−D. Each side has an exclusive remainder of area D. Let a and b be the integrated powers relative to nominal, with instantaneous power between 1−e and 1+e.

The fractional departure from the pair mean is |a−b|/(a+b). For the worst bound, dim the common part and the losing side, then brighten the winning side. This gives

    |a−b|/(a+b) ≤ eD/(1−e+eD).

Equal rectangular exposures of length T displaced by δ have D=min(1,|δ|/T) and attain this limit. For δ=T/N any kernel supported in a window of length T has distance at least 1/N from its translate. Translate N times. The first and last kernels have disjoint interiors and distance one. The triangle inequality proves the claim for ordinary densities. A uniform shutter is optimal for this distance.

### Could a different shape reject still more flicker?

The power ratio itself has a slightly different optimum. Take even N, delays up to T/N and 0<e<1. To guarantee relative error at most q, the larger integrated power can be at most R=(1+q)/(1−q) times the smaller. Split a candidate kernel into N bins of masses pᵢ starting at zero and extend by zeros. At a delay of one bin, choosing the brightest permitted light wherever the coefficient is positive and the dimmest elsewhere requires

    F = Σ max(0,pᵢ−R pᵢ₋₁) ≤ (1−e)(R−1)/(2e)
    G = Σ max(0,pᵢ₋₁−R pᵢ) ≤ (1−e)(R−1)/(2e).

The two recursions give pᵢ ≤ min(Rⁱ F, R^(N−1−i) G). Sum the first estimate over the first half and the second over the rest. The mass must reach one, so

    1 ≤ (1−e)(R^(N/2)−1)/e,       q ≥ tanh[−log(1−e)/N].

A piecewise constant shutter with masses proportional to R^min(i,N−1−i) at equality attains the bound. In the overlap, adjacent heights differ by a factor of at most R. Only the boundary bin contributes positive excess, and shorter shifts reduce that excess. This proof assumes two identical shapes related by translation. At N=2500 and e=0.02 the optimum is 8.081083 ppm. The improvement over a box is less than 0.083 ppm. Use the simpler rectangular exposure for the first test.

## Try to reverse the sign

~~~text
one 10 ms slot, exaggerated delay

wheel power       high   low──────────────────────────
reference power   low──────────────────────────   high
left halves       |========== 2 ms ===========|
right halves             |========== 2 ms ===========|
                  0     100 µs                2 ms   2.1 ms
~~~

Use the [split detector geometry](CrossRead.md). Set the mirrors to 440 and 433.436975 µrad. The wheel beam is at 1.02 only during the left-exclusive interval, the reference at 1.02 only during the right-exclusive interval. Both are otherwise at 0.98. The wheel right and reference left powers average 0.98, the other halves 0.982. Normalize the four currents R,L,r,l by 8 µA. The readout 25000(Rl−Lr), limited to ±20, gives **−11.285577** in units of 51.7 mV. Repeat with 0.8 µs edges and matching skew. The target is +12.133330. Changing the delay alone without retiming the light is a separate control.

## Can the latch survive motion and photon noise?

Allow measured deviations of the two kernels to add 0.00008 to D, giving D≤0.00048. At e=0.02 the mismatch is below 9.796 ppm. Including 20 ppm residual gain on each calibrated half costs less than ε=31 ppm. The power histories can be different on the two beams. Both halves of one beam must see the same incident history before temporal weighting.

Use the final 47.958 s of a read, with signed simultaneous gap at least 6.563025 µrad, both angles within ±700 µrad and speeds at most 100 µrad/s. Across all channels keep the time span within 2.1 ms. The smallest cross-time gap g is then 6.353025 µrad. Each half is a positive average of its angular response after factoring out its own illumination. The right response increases and the left decreases. Replace the two mirrors by the closest possible angles as in the [motion argument](Sampling.md#what-if-both-mirrors-turn).

For each beam let S and C be the ideal sum and difference of the normalized currents. The [finite aperture bounds](Readout.md) give 0.983<S≤1, |C|≤0.112, C′≥157 and |S′|≤1 per radian. With perfect gains twice the determinant is C₁S₂−S₁C₂. Worst gains weight the positive product by (1−ε)² and the negative by (1+ε)². The ε² term helps. The loss in the doubled determinant is at most 2ε(S₁S₂−C₁C₂). With an additive allowance of 0.2 units the signed drive exceeds

    12500 × 0.98² × [(157 × 0.983 − 0.112) g − 2ε(1+0.112²)] − 0.2
       > 10.808338                 (g in radians).

**Conditional photon count check.** Assume direct counting in ideal boxes and independent Poisson increments conditional on the four prescribed intensities for each slot. The unit count N₀=8 µA × 2 ms divided by the elementary charge exceeds 9.98 × 10¹⁰. Before residual gains each normalized mean is at most 0.556 × 1.02. Each coefficient in the linear part of the noisy determinant, including both gains, is below 0.568 in magnitude. For t=0.79/25000, the two-sided probability of exceeding t in that linear part is at most

    2 exp[−N₀ t² / {2(4 × 0.568³ + 0.568 t/3)}].

This follows by multiplying the centered Poisson generating functions and using exp(x)−1−x ≤ x²/[2(1−|x|/3)] for |x|<3. For each single half take t=50 ppm, variance factor 0.568 and coefficient one. A union bound over 25,000 slots and four halves gives failure probability below 1.6 × 10⁻²⁵. On this event's complement the two quadratic products cost less than 50000 × 1.00002² × (50 ppm)² rounded up to 0.000126 units.

Require synchronous holds updated every 10 ms without gaps. Allow 20 ms processing and up to 10 ms wait plus the exposure span. At least 9.99 time constants of 4.7958 s remain. Even after subtracting 0.790126 from the drive and starting at −21, first-order tracking ends above **10.0167**. Clip only after subtracting the products. The remaining margin is less than one millivolt. This probability covers ideal counting alone. The thermal position estimate does not supply the speed guard. Identical 0.2 ms exposures would have D=0 yet collect ten times fewer photons. A bound on kernel mismatch cannot certify noise bandwidth, amplifier noise or feedback within an exposure.

For a suspended receiver the [mechanical speed estimate](Speed.md) reduces the motion allowance to 5 µrad/s on the specified events. It also separates optical pointing errors from actual mirror motion.

## Smallest useful bench test

Use a shared tilt stage, two independently modulated 10 µW beams, two split diodes with 20 µm gaps and four gated integrators. At 8 µA total current a typical half collects about 7.9 nC. A 10 nF capacitor gives about 0.79 V and the ideal shot noise is roughly 36 fC or 3.6 µV. Sample synchronously at 100 Hz. Fit each integrator to its collected charge before multiplying. Keep each half linear throughout the calibration sweep. Use a common clock with 0.1 µs or finer timing steps and record all four traces.

1. Measure dark offsets, saturation and reset residue. At equal angles scan a short optical pulse across both shutter edges. Normalize each impulse response, estimate D including calibration uncertainty and reject D above 0.00048.
2. Inject the opposing edge bursts and repeat with no modulation, reversed gap and swapped detector cables. Sweep skew through 100 µs. Test 0.8 µs with fast edges, then vary the mirror speed. Save the raw powers to compare the measured kernels against the integral directly.
3. With light steady, measure charge variance versus power and channel covariance. Test the held voltage over a full read. A measured noise floor above the conditional model requires a new margin calculation before suspension tests.

Allow roughly USD 150–500 for a clock, switches, integrators and passive components if the optical stage, modulators and acquisition system are available. This planning estimate excludes precision calibration. No measurements are claimed. To establish gravitational coupling proceed to the [mass exchange controls](Controls.md).
