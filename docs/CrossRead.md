# Read two spots without moving the beams

A split photodiode tells us which half of a spot is brighter. If a beam dims, the difference current shrinks even at fixed angle. Subtract two such differences and a genuine twist can appear to point the wrong way. The two unused sums tell us how much light each detector actually received.

[Change the illumination](../examples/shape.html) · [Measured quantities in the simulation](../results/cross_read.txt) · [Reproduce](Reproduction.md)

## Four currents at the same instant

Use the [two mirrors](Readout.md) on the wheel and its reference. Let R,L be the right and left currents from the wheel. Let r,l be the corresponding reference currents. Divide all four by the same calibration current of 8 µA. Form a sum S and a difference C on each detector. Compare the fractions C/S by cross multiplication. This avoids division when a spot leaves the detector.

~~~text
wheel right × reference left ──┐
                               subtract → scale → limit → track → hold → motor
wheel left  × reference right ─┘
~~~

    C₁ S₂ − S₁ C₂ = 2(Rl − Lr)
    target = clip(25000 (Rl − Lr), −20, 20).

Each product includes both beams. Multiplying their powers by a and b multiplies the difference by ab before limiting. The sign survives positive power changes. The available drive still depends on the product. A dark beam gives zero. Unequal responses of the two halves do change the sign near balance.

## How much headroom is left?

Use the final 47.9583 s of a read. Assume both angles lie within ±700 µrad and the true signed difference after pointing errors is at least 6.563025 µrad. For the translated Gaussian of radius 1 mm, mirror distance 50 mm, half aperture 3 mm and half gap 10 µm, put u=50 tan(2θ) and p(x)=√(2/π) exp(−2x²). The sum integrates p(x−u) over the two active strips times the vertical acceptance.

The [edge bounds](Readout.md) give |u|<0.0701, C′>157 per radian and |C|≤0.112 at nominal power. The missing strip takes at most 0.02 × 0.799 of the light. Each outer tail and vertical loss is below 10⁻⁶. Thus S>0.983. On the gap |p′|≤4 × 0.0801 × 0.799. Multiplying by the gap width and adding the two outer edge terms before multiplying by |u′|<101 gives |S′|<1 per radian.

Hold the reference angle fixed. The derivative of the unscaled comparison is at least 157 × 0.983 − 0.112. Its value at equal angles is zero. Allow each of four residual half gains to differ from unity by 20 parts per million. Each current at nominal illumination is bounded by (1+0.112)/2. The comparison error is at most 4 × 0.556² × (1.00002²−1). With either beam allowed to dim by 2%, the worst signed drive including an additive 0.2 allowance exceeds

    12500 × 0.98² × [(157 × 0.983 − 0.112) × 6.563025 × 10⁻⁶
                       − 4 × 0.556² × (1.00002² − 1)] − 0.2 > 11.3569.

The limiter can still deliver at least 19.8 when saturated correctly. From a signed initial voltage of −21 units, ten tracking time constants give more than 11.355 units, above the hold threshold of 10. Each unit is 51.7 mV. The bound is conditional on instantaneous matching, calibrated spot shapes and unsaturated current and product stages. It allows arbitrary power variation inside the range when all four measurements are synchronous.

## Try to defeat the circuit

1. Use enclosed 10 µW beams, two split detectors and a calibrated tilt stage. Give each half a linear 100 kΩ transimpedance stage with headroom beyond 0.82 V. Sample all four channels together. Subtract dark currents, check linearity at several powers and scan a common tilt in both directions. Fit a fixed relative product weight at zero differential angle, freeze it, and test the residual over the whole scan. Matching at one angle does not match the waists.
2. Set angles to 440 and 433.436975 µrad. Dim the first beam by 1% and brighten the second by 1%. The direct subtraction gives −4.358 units. The simultaneous products predict **12.828787** units. Repeat with reversed differential twists and rapid common motion. A power change at fixed twist must preserve sign until a channel drops out.
3. At 98% power in both beams reduce the wheel right and reference left gains by 600 ppm and increase both others by 600 ppm. Expect **−1.559888** units. At 20 ppm expect +11.859269. A failure at the smaller error or persistence of a positive sign under the deliberate large error calls for checking offsets, clipping and timing.
4. For an autonomous receiver implement the products locally before limiting. With 0.8 V representing unit current, the entire 0.2 additive allowance corresponds to 5.12 × 10⁻⁶ V² at the product difference. With a 1 V multiplier reference that is 5.12 µV. Measure multiplier drift and settling through both rails. Independent shot noise near balance gives about 0.0008 rms voltage units in a 0.052 Hz bandwidth at nominal power. Test pedestal and thermal drift over the full clock. A sampled analysis on a bench only qualifies the sensor.

Allow USD 1,000–4,000 for the optics and mounts plus roughly USD 300–1,500 for four current channels and a synchronized acquisition or product board, assuming a suitable angular stage and test equipment. These are planning estimates. A powered board still needs measured dissipation, stability and recovery.

With the two dimmed beams and fixed adverse 20 ppm pattern the moving-frame simulation passes 80 writes. Halving the step from 1/4 to 1/8 changes every endpoint by less than 1.48 × 10⁻⁷ rad. Removing gravity spoils 36 writes. This is a deterministic calculation. A real balance must also pass the [force controls](Controls.md) and [thermal tests](Thermal.md).

The illumination factors need not cancel when two half currents are sampled at different times. [Delay one read](Sampling.md) to expose this failure and test a pair of matched exposures.
