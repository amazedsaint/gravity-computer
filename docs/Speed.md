# Will a moving mirror spoil a two-millisecond exposure?

The receiving wheel turns nearly 23 degrees when it writes a bit. The photodiode needs to distinguish a twist of a few millionths of a radian when it reads one. The clock makes both possible. We only use light from the quiet end of each read.

In a seven-wheel model at 300 K the mechanical mirrors move at less than **5 µrad/s** over the final read windows, subject to the bath and force assumptions below and a small probability of a thermal excursion. Across 2.1 ms the displacement is at most 10.5 nanoradians. This leaves a conditional signed latch level above **10.41539** at 0.8 µs shutter skew. The level needed to write is 10.

[Try the readout](../examples/crossings.html) · [Rational bounds and trajectories](../results/speed.txt) · [Run the checks](../experiments/speed.py)

## The signals and the clock

A parent wheel between two inputs senses the sum of their gravitational torques and a fixed bias. A local optical readout charges a voltage hold. Electric power turns the same wheel to ±π/8. Its mass distribution now pulls on two neighboring receivers. Each receiver has its own other input and a further load. All seven wheels share one support. A spherical reference above each hub measures the twist caused by support motion. The difference between the two mirrors carries the signal.

Use wheel inertia I=0.023 kg m² and stiffness K=10⁻⁵ N m/rad. Time below is in units of √(I/K)=47.9583 s. Each phase lasts 34 units. One word uses preparation, three pairs of sense and write phases and clearing. There are five read windows over 272 units. At a receiving site, the command stays fixed at the bias B=9.723 µrad throughout sensing. This allows us to integrate the photocurrent without moving the wheel in response to individual photons.

~~~text
one sense phase
0                         17                      33        34
|──── reset motion ───────|──── settle near zero ──|── read ──|
                                                    47.96 s
each 10 ms slot           expose for 2 ms → integrate → hold
write phase               close feedback → move the same masses
~~~

## Bound the rate caused by the actuators

Let s denote differentiation in mechanical units. Write D=(s+1)². The forced wheel angle is v+u/D where u includes the command, gravity and disturbances in equivalent radians. The virtual reference v is the response of a perfectly matched bob to the support. With matched rates the [angular momentum equations](Yaw.md#bounding-the-moving-frame) give v=0.0023 H Σuᵢ and

    H = (s²/D²) h₀/(1+0.0175 h₀ A)
    h₀ = s²/(s²+0.05s+0.01)        A = (2s+1)/D.

The absolute impulse masses of h₀ and A are below 5.14 and 1.28. Differentiating the first factor gives impulse exp(−t)(1−3t+3t²/2−t³/6). Its polynomial has squared integral one under the unit exponential density. Cauchy–Schwarz and the feedback series give ‖sH‖₁<5.81. This differentiates the impulse response and requires no bound on command derivatives.

The [rational pole enclosures](../experiments/yaw_bounds.py) give two slow poles with real part below −0.0245, modulus below 0.1 and residues of magnitude below 0.000547 in H. Two fast poles have decay above 0.88, modulus below 1.155 and residues below 220. The double pole contributes −t exp(−t)/0.0175. Weight each simple residue by its pole modulus. The absolute derivative tail after 33 units is bounded by

    2 × 0.000547 × 0.1 exp(−33 × 0.0245)/0.0245
    + 440 × 1.155 exp(−33 × 0.88)/0.88
    + 33 exp(−33)/0.0175 < 0.0021.

Allow each critically damped reference an independent fixed rate error within 0.01%. The extra feedback norm on v is below 0.00000644. It commutes with differentiation for zero initial forced data. From |u|≤0.394 we get |v′|≤0.0161 × 5.81 × 0.394/(1−0.00000644)<0.037 globally.

Subtract each constant ideal command for the current sense phase over the entire past. The integral of the differentiated response is zero. The most recent 33 units have residual at most 0.00048. Older commands differ by at most 0.786. Thus

    |v′| ≤ 0.0161 (0.786 × 0.0021 + 5.81 × 0.00048)
             + 0.00000644 × 0.037 < 0.000072.

For the receiving wheel add the response of s/D. Its absolute impulse mass is 2/exp(1) and its mass after 33 is 33 exp(−33). Subtract the fixed bias. Bound the recent torque by 2232+0.15 × 97.23 pN m, divide by K=10⁷ pN m/rad, and allow 0.4 rad in the old tail. For the reference add the mismatch contribution 0.000348 × 0.037. Dividing by at least 47.95 seconds gives forced rates below 4.96 and 1.78 µrad/s respectively.

## Check the speed between samples

The [thermal model](Thermal.md) starts the free mechanical part in equilibrium. Even with continuous velocity, white torque noise prevents us from assuming an ordinary acceleration. Instead write each velocity on a short interval as its initial value plus an integrated drift and a Brownian increment.

Let Q=M⁻¹ be the inverse inertia matrix in mechanical units, C the drag, L the spring matrix and a=kBT/K. In the order seven wheels, seven references and yaw,

    Q = diag(1,…,1,11.5,…,11.5,0) + 0.0023 u uᵀ
    u = (1,…,1,−1) with only the yaw entry negative.

The free position and velocity covariance blocks are aL⁻¹ and aQ with zero cross block. The drift of velocity is −Q(Lq+Cp). At any instant this gives the following bounds for each local coordinate i. Replace Q by its entrywise absolute value and use the largest allowed diagonal spring and drag entries in the products.

| Quantity | Variance or variance rate | Upper bound |
|---|---|---:|
| Initial velocity | a Qᵢᵢ | 4.8 × 10⁻¹⁵ |
| Brownian increment per unit time | 2a (QCQ)ᵢᵢ | 1.92 × 10⁻¹⁴ |
| Drift bᵢ | a (QLQ+QCQCQ)ᵢᵢ | 2.4 × 10⁻¹⁴ |

Call the bounds V₀,V₁,V₂. Divide each final unit into 16 intervals of length d=1/16. The initial Gaussian and the Brownian maximum exceed 12√V₀ and 12√(dV₁) in absolute value with probabilities at most 2 exp(−72) and 4 exp(−72) by Gaussian tails and reflection. For the drift, Cauchy–Schwarz bounds every squared partial integral by d times the full integral of bᵢ². Jensen's inequality and the Gaussian square moment give

    E exp[∫ bᵢ² dt / (4dV₂)] ≤ √2.

The probability of a drift integral larger in magnitude than 12d√(2V₂) is therefore at most √2 exp(−72). Add the three thresholds and divide by the physical time unit. A union over two mirrors, five windows and 16 subintervals bounds the chance of exceeding **0.030 µrad/s** by less than 6.4 × 10⁻²⁹. No independence between these terms is required.

## From angle to a write

On the [position guards](Thermal.md#why-both-guards-suffice), the deterministic simultaneous gap exceeds 0.7544B after reserving 0.02B each for reference mismatch and measurement. Give back the measurement allowance before accounting for optics, then subtract 0.075B for free differential motion. Retain 0.695B. The wheel and reference effective angles stay inside ±700 µrad under the [individual angle bounds](Readout.md) with the following pointing allowance.

Allow each optical path to wander independently within 97.23 nrad of its mechanical direction, equivalent to 9.723 nm of spot motion at the nominal lever near neutral. Compare any two times within 2.1 ms. Move just the mechanical reference from the wheel time to the reference time, then subtract both pointing allowances. No derivative of the pointing error is needed.

    g = 0.695 × 9.723 − 2 × 0.09723 − 5 × 0.0021 = 6.552525 µrad.

Use the four-current comparison 25000(Rl−Lr) in units of 51.7 mV after normalizing the currents by 8 µA. Each beam may vary by 2%. Two 2 ms boxes with skew 0.8 µs and additional kernel distance 0.00008 give D≤0.00048. With 20 ppm gain error set ε=1.00002[1+D/(49+D)]−1. The [aperture and counting inequalities](Shutter.md) then give a lower signed drive, with g in radians,

    12500 × 0.98² [(157 × 0.983 − 0.112)g − 2ε(1+0.112²)]
        − 0.2 − 0.790126 > 10.41683.

Allow 20 ms of processing, a wait of at most 10 ms, a 2.1 ms exposure span and synchronous holds without gaps. From a signed initial level of −21 the remaining 9.99 electrical time constants give a final level above 10.41539. The guaranteed excess above ten is about 21.5 mV. Feedback 16 tanh(h+δ) with |δ|≤0.1 keeps the signed level above ten. The resulting ±π/8 command error stays below 10⁻⁸ rad, within the hold budget used in the next sense phase.

The [position event](Thermal.md), velocity event and conditional ideal counting event together cost less than 1.21 × 10⁻²² in failure probability for one word. This uses the equilibrium viscous bath, bounded mechanical disturbances, conditional Poisson statistics for ideal exposures, the stated timing and calibration, and the powered write model. It is a union bound on specific model errors. A real filter with the same D can have different count noise. Uncontrolled vibration, loss of alignment, stray torque and reset faults remain outside it.

## Try to make it fail

The [numerical experiment](../experiments/speed.py) evolves seven wheels and references with yaw, all gravitational interactions, thermal motion and local powered writes on all 16 input words. During a read the latch relaxes toward zero before the final sampling window. Use 4,792 successive 10 ms holds ending at the write. Exposures finish 20 ms before their hold starts. The simulation interpolates mechanical angles linearly and samples the midpoints of the common and exclusive parts of each exposure. The wheel beam brightens only on the early edge and the reference only on the late edge. No pointing error or gain drift is injected.

| Control at mechanical step 1/8 | Wrong signs in 80 writes | Outside 0.001 rad |
|---|---:|---:|
| 0.8 µs skew with photon noise | 0 | 0 |
| Remove intersite gravity | 36 | 36 |
| 100 µs skew with photon noise | 28 | 28 |

With photon noise off and the same free thermal path, halving the mechanical step changes the final latch samples by at most 0.001101 units. The records are [here](../results/speed.txt). The stochastic integrations test the controls. They cannot measure the small tail probability above.

Before suspending a wheel, drive two calibrated mirrors through the measured trajectories. Inject independent pointing errors at 97.23 nrad, check the 0.8 µs skew and try the 100 µs reversal. Record spot motion against a separate position monitor, shutter responses, charge noise and held voltage. Repeat with a suspended wheel and bob, measuring relative motion and support yaw. Only then use the [blinded mass exchange](Controls.md) to separate gravity from electrical and mechanical coupling.

The [serial adder](Line.md) uses the same optical comparison. Its much larger moving support needs a separate estimate of the reaction and noise during 212 reads per word.
