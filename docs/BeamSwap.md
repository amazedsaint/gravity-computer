# Can the balance check its own detectors?

A gravity receiver compares two mirrors. The wheel twists under its neighbors' pull. A suspended sphere follows the rotation of the common support. The wheel can lead the sphere by only 6.56 microradians while both turn by hundreds of microradians. A small difference in detector sensitivity can make the leading mirror appear to lag.

Read each mirror with **both detectors**. If a detector consistently responds more strongly, it will do so for both mirrors. We can use this symmetry to remove the false signal before the motor turns.

[Exchange the paths](../examples/window.html) · [Stage and wheel calculations](../results/beam_swap.txt) · [Reproduce](Reproduction.md)

## How to wire the test

Use the [finite split detectors](Readout.md) with a 10 µW beam on each mirror. Each 6 mm square detector measures the difference between the light on its right and left halves in units of the calibrated incident current. With a 1 mm Gaussian radius and a 50 mm path, the slope of the ideal response C is between 157 and 160 per radian throughout ±700 µrad. The [suspension analysis](Yaw.md) explains how a positive or negative angle difference represents the answer to NAND.

Place a two-input, two-output optical switch in the reflected beams. Preserve horizontal image orientation and magnification in both paths. The clock changes the paths and the polarity of the subtraction. It never tests the sign of the signal.

~~~text
slot                         1         2         3         4
detector A sees            wheel     sphere    sphere    wheel
detector B sees            sphere    wheel     wheel     sphere
difference integrated       A−B       B−A       B−A       A−B
                            └────────── equal weights ───────┘
                                          ↓
                          average → gain → limit → track and hold
~~~

Each slot lasts 25 ms. Center a 20 ms integration inside it. Blank the remaining time to allow switching and settling. Hold the completed average while collecting the next four readings. Use a charge integrator and a second storage capacitor so the motor sees a continuous target. Apply the factor 12500 and the ±20 limit **after** averaging. The electrical time constant is 4.7958 s, with voltage h measured in units of 51.7 mV.

For frozen angles θ and r, let the detector responses be F and G, with any fixed zero offsets. The average of a direct and exchanged read is

    [F(θ) − G(r) + G(θ) − F(r)] / 2
      = [F(θ) − F(r) + G(θ) − G(r)] / 2.

Even unequal nonlinear responses preserve the sign if both are increasing. A differential pedestal added before polarity reversal cancels if it is affine in time over the four exposures. The weights +1, −1, −1, +1 sum to zero and their first time moment is zero.

## When the mirrors move

The following requirements apply in the final 47.9583 s of each read. The [thermal argument](Thermal.md) supplies the signed angle margin on its good event. Motion within an exposure pair, optical routing errors and electronic stability are additional bench requirements.

* Before route errors, each angle is within 699 µrad and the signed difference at corresponding times is at least 6.563025 µrad. Each optical route adds at most 0.05 µrad to the error of a spot.
* Each mirror moves by at most 2.5 µrad between corresponding instants of adjacent exposures. A continuous speed limit of 100 µrad/s suffices. Checking only the exposure centers would miss fast vibration.
* Each detector has slope at least 0.99 × 157 per radian throughout the illuminated range. Its curve stays fixed within a pair. The uncanceled mean pedestal after reversal is at most 8 parts per million of one illuminated current.

Pair slot 1 with 2 and slot 4 with 3. Call the direct slot i and exchanged slot j. Assume the wheel leads. Detector A compares θᵢ with rⱼ and detector B compares θⱼ with rᵢ. Each gap is at least 6.563025 − 2.5 − 0.1 = 3.963025 µrad. The sum of the two gaps equals the sum of the simultaneous gaps after including route errors. The common motion therefore costs nothing further in the sum. For a negative bit reverse both differences. Integrate over corresponding instants within each pair. Including the 0.2 target allowance, the signed drive is at least

    g = 12500 [0.99 × 157 × 6.463025 × 10⁻⁶ − 8 × 10⁻⁶] − 0.2.

The first completely valid held block takes at most 0.2 s to arrive. From a worst signed voltage of −21 there are more than 9.95 electrical time constants left. Thus

    signed h ≥ g − (g+21) exp(−9.95) > 12.25.

A signed voltage of 10 at transfer suffices to retain the answer. If the second exposure of each detector adds a fractional gain change relative to nominal of at most 0.001, multiplying the ideal contrast, |C| ≤ 0.112 costs at most 1.4 in target units. The same calculation gives **h > 10.85**. This is a separate perturbation model. Arbitrary changes of the response curve are outside it.

## Try to break the cancellation

At θ = 440 µrad and r = 433.436975 µrad use gains 0.99 and 1.01. The following values are in normalized voltage units.

| Where the error enters | Direct slot | Exchanged slot | Final target |
|---|---:|---:|---:|
| Fixed detector gains | −4.358 | 30.436 | 13.039 |
| Same gains, limit each slot first | −4.358 | 20 | 7.821 |
| Gains travel with the beams | −4.358 | −4.358 | −4.358 |

The middle row loses the retention guarantee. The last row has the wrong sign. Swapping electrical labels after detection will not exchange the optical paths. A disturbance carried by the beams is indistinguishable from an angular difference in this test.

A [moving-stage simulation](../experiments/beam_swap.py) sweeps at 100 µrad/s, includes route errors, an affine pedestal and an adverse 8 ppm residual. Integrating each exposure with 8 or 32 subintervals gives a signed target above 12.66 for both signs. A separate slow-motion approximation freezes angles over each block in the seven-wheel equations. It passes 80 writes and fails 36 with gravity removed. That approximation does not measure switching transients or establish the required speed bound.

## Smallest useful hardware trial

Keep the two mirrors on a calibrated tilt stage before adding the suspended masses. Use an enclosed 1064 nm optical path with beam stops. Add an image-preserving relay, a polarization switch with two outputs, matched analyzers and a clocked analog integrator to the [two-spot setup](Readout.md). Allow roughly USD 1,500–6,000 extra for relay optics, polarization control, driver and electronics, excluding instruments. This planning range needs quotations and an optical design that fits the measurement tolerance.

At 0.8 A/W one illuminated detector supplies 8 µA. The 8 ppm allowance is 64 pA. One possible scale for a 20 ms exposure is a 1 µF integrator. Even a 16 µA differential current gives 0.32 V per slot, so allow at least ±1.28 V of linear range plus headroom. A persistent 64 pA leaves only 5.12 µV over all four exposures, equivalent to 5.12 pC of uncompensated switch charge. Measure reset injection and drift with dark inputs first.

The 0.05 µrad route allowance means 5 nm at the detector. Sweep the switch with both mirrors fixed and measure repeatability and image parity. For coherent leakage with power fraction p the interference term can reach 2√p of full intensity. Spending 8 ppm on that term alone would require p ≤ 1.6 × 10⁻¹¹ in the worst overlap. Check by varying relative phase and blocking each beam in turn. Independent light sources or frequency separation may reduce the beat, with their power errors then following the beams. Vary optical power separately from detector gain and record all four raw slot charges.

Reject the design if the calibrated sign fails, a rail clips before averaging, or measured motion or drift exceeds the hypotheses. Only a separate [blinded mass-reversal experiment](Controls.md) can test whether gravity supplied the torque.
