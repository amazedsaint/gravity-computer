# Can the same balances add again?

Add 15 and 0 with a carry of one. Photograph the positions, clear the drive, load 3 and 5 with no carry and start again. The correct displays are 16 and 8. The first answer tests whether a carry travels the length of the line. The second tests whether we can use the line while its support still remembers the first calculation.

**Both records and all 424 writes pass in a simulation with one moving support.** The computer uses electricity, light and a fixed clock. Gravity supplies the intended signal between stations. We have yet to identify that force in a real machine.

[Change the load](../examples/line.html) · [Size a run](../SDK.md#plan-repeated-additions) · [Read every write](../results/line.txt) · [Rational checks](../results/line_bounds.txt)

## What the second addition inherits

Each site has a horizontal wheel with alternating heavy and light tips. Turning by ±π/8 swaps which tips face the next station. A held one twists a neutral neighbor by about −9.723 µrad, a zero by the opposite amount. Add a positive bias B of 9.723 µrad. The net angle has the NAND sign. To write AND, reverse the measured voltage. Keep the same bias and the same positive feedback.

~~~text
prepare     sense and write one digit        retain carry on wheel 9
             1 · · · 16 ticks                    ↓
digit 0     0 1 2 3 4 5 6 7 8 9 10
digit 1                     8 9 10 11 12 13 14 15 16 17 18
                             ↑
                         incoming carry
~~~

The [16 rows of instructions](Carry.md#wiring-by-position) use 53 writes per digit. Each active site has two neighbors that hold throughout sensing. Within each eight-site record the first two positions duplicate the sum. The rest distinguish the inputs. The next digit can overwrite the shared carry. For n digits there are N=8n+3 wheels. One word takes 32n+2 phases of 34 units including preparation and clearing. Time is in units of √(I/K)=47.9583 s, with I=0.023 kg m² and K=10⁻⁵ N m/rad.

Each wheel has a 2 kg spherical reference 25 cm above its center. The two mirrors are read through separate split detectors. The [timed read](Speed.md) multiplies the right wheel current by the left reference current and subtracts the opposite product. After normalization by 8 µA per beam, multiply this difference by 25000, clip to ±20 and apply the programmed polarity. A powered latch tracks the result. Voltage h is in units of 51.7 mV. The time constant is 0.1. Holding uses target 16 tanh(h+δ) and command (π/8)tanh(h+δ). During sensing the wheel feels a constant positive bias regardless of the latch. The latch can relax toward zero until the last read window.

Clearing grounds the targets and sets the commands to zero. Save the labels first. The loader supplies fresh ±16 voltages. **Only the voltages are reloaded.** Angles, velocities and thermal motion continue. This assumes the loader respects the torque limits, with no impulse or unbudgeted heat. It leaves the cost and physical preservation of the exported record open.

## A support that can carry the mass

At 25 cm pitch the 4 kg of tips and reference at each station give orbital inertia

    J_orbit = 4 (0.25)² Σ [i−(N−1)/2]² = N(N²−1)/48 kg m².

Sum from i=0 to N−1. Let J include the frame and this orbit, excluding all local spins. Choose J=(400/357)J_orbit or larger. For n≥4 we have J≥1000 kg m² and N/J≤0.035 in SI units. At four bits only 107.5 kg m² remains in the nominal design for the support, equivalent to a uniform 17.85 kg bar spanning 8.5 m. A heavier frame is allowed if the yaw stiffness and drag scale as 0.01 J/2300 and 0.05 J/√2300. At J=1000 these are 0.004348 N m/rad and 1.043 N m s/rad. A rigid frame with this single mode is a strong assumption.

At each hub use angles θ and r relative to the frame for the wheel and reference. Write s for differentiation, D=(s+1)², E=s²+0.05s+0.01, and u for command plus torque divided by K. Both local equations contain the same negative yaw acceleration. A virtual bob v with matched response satisfies Dv equal to that acceleration. The forced wheel angle is v+u/D. Each actual forced reference angle is Dv/(s+λ)² with constant |λ−1|≤0.0001. Rotation of the whole line leaves its gravitational energy unchanged. Summing angular momenta as in the [yaw equations](Yaw.md#from-angular-momentum-to-the-optical-signal) gives, at matching,

    v = (I/J) H Σuᵢ,     H = H₀/(1+α h A),     H₀ = s⁴/(D² E)
    α = 0.025 N/J ≤ 0.000875,     h = s²/E,     A = (2s+1)/D.

The useful fact is that the orbital inertia grows faster than the number of drives. A bound uniform in N follows without fitting the poles for each machine.

## How long does a write disturb the next read?

Use the integral of the absolute impulse response as the norm. The bounds on h and A are 5.14 and 1.28. Cauchy–Schwarz with weight exp(−t) bounds the impulses of s²/D² and s³/D² by √2 and 1 in this norm. The geometric series ratio is at most z=0.0057568. Thus H and sH have norms below 7.32 and 5.18. For either response, replacing the denominator by one costs at most z times the corresponding norm bound.

For the remaining tails, expand H₀ as

    (6100s+989)/(9437184 E) + Σ cⱼ/(s+1)ʲ
    c₁,…,c₄ = −1525/2359296, 73675/73728, −525/256, 25/24.

The first term is a damped sinusoid with decay 1/40. Each other impulse is exp(−t)t^(j−1)/(j−1)! times its coefficient. Differentiate for the rate estimate. Including the denominator correction, the mass of H after 17 units is below 0.072 and that of sH after 33 below 0.033. The [fraction calculation](../experiments/line_bounds.py) verifies the identity and integrates absolute envelopes.

Reference mismatch adds feedback of norm below 3 × 10⁻⁷ by the [mismatch estimate](Yaw.md#bounding-the-moving-frame), using N × 0.002/J ≤ 0.000070. Denote this bound by ε. For either norm M and tail T above, the corresponding peak and late response bounds are

    peak = 0.000805 M × 0.394/(1−ε)
    late = 0.000805 (0.786 T + 0.00044 M) + ε peak.

Indeed the integral of either response is zero. Subtract the constant ideal commands of the current phase from the whole past. The old changes are at most 0.786 rad and the current deviations below 0.00044. The subtraction covers preparation, clearing and the entire preceding computation. It gives |v| below 50 µrad after 17 units. Convolving the reference mismatch over the last 16 units and bounding the older tail by the global peak gives |r−v| below 18 nrad during the last unit.

## Close the mechanical and optical bounds together

The [tip sums](Balanced.md#why-remote-wheels-stay-within-budget) allow arbitrary distant motion. Add the foreign spheres. At j pitches their distance from any tip is at least dⱼ=√[(0.25j−0.1)²+0.25²] metres. In pN m sum 8 × 66.743 × 0.1/dⱼ² over j≥1, including both sides. For the derivative add the same sum with 0.02/dⱼ³. This differentiates the inverse-square force. From j=35 use dⱼ≥0.24j and integrate the decreasing bounds from 34. The spheres give zero torque at neutral by reflection. Including the tips gives total torque below 1800 pN m and slope below 4800 pN m/rad.

Require extra torque below 0.15b on sensing, b=97.23 pN m, and 0.00025 rad equivalent command error otherwise. Once feedback reaches signed h≥10 the saturation deficit is below 10⁻⁸ rad for |δ|≤0.1 and target error ≤0.2. Thus 0.00025001+1800/10⁷<0.00044 as used above. Start with the loaded voltages and the forced mechanics at rest.

With F(t)=(1+t) exp(−t), bound the free wheel motion by 1 µrad throughout. From 17 units into a sense phase the neutral angle is bounded by

    0.000050 + 0.4 F(17) + (1800+1.15b)/10⁷ + 0.000001 < 0.0003 rad.

A neighbor that has held its command for at least 34 units at these times has error below 0.000050+0.8 F(34)+0.00044+0.000001 < 0.0005 rad. The same estimate applies at each write endpoint. There is no need for this tight error during a phase transition.

Over the final unit allow 0.02B for mismatch and 0.075B for free differential motion. With nearest-neighbor and distant errors in pN m the signed simultaneous difference divided by B exceeds

    1 − [1.87+0.27+4800 × 0.0003+0.15b+(1800+4b)F(16)+0.4 × 10⁷ F(33)]/b
      − 0.02 − 0.075 > 0.7181.

The forced wheel speed adds the impulse of s/D to the late frame rate. Its norm is 2/exp(1), with tail 33 exp(−33). Use (1800+0.15b)/10⁷ for the recent input after subtracting bias. For the reference add 0.000348 times the global frame rate. Both forced speeds are below 3.27 µrad/s. Including the free speed on its guard gives less than 3.30 µrad/s. Both mirrors fit inside ±700 µrad even with the reference and pointing allowances.

Use only 0.695B and 5 µrad/s. With 97.23 nrad pointing allowance per spot, 0.8 µs skew, 2 ms exposures, ±2% illumination changes and the [gain, counting and timing assumptions](Speed.md#from-angle-to-a-write), signed h ends above 10.41539. Changing the polarity changes the desired sign as well. The feedback therefore supplies the next held command. This completes the induction for any finite number of scheduled additions on the stated events.

## What probability does this argument control?

Use one stationary 300 K [viscous bath](Thermal.md) at initialization, including the frame. For a check uniform in N write the inverse mass as Q=diag(d)+m uuᵀ, with m=I/J, d=1 for wheels, 11.5 for bobs and zero for yaw. The vector u has ones except −1 at yaw. For diagonal X,

    (QXQ)ᵢᵢ = Xᵢ dᵢ(dᵢ+2m) + m(m Σ Xⱼ).

Expand QCQCQ similarly using X=C diag(d) C and adding m(dᵢCᵢ+m ΣCⱼ)². Bound m and Nm only after canceling the yaw inertia in the sums. The three variance ceilings of the [velocity argument](Speed.md#check-the-speed-between-samples) hold. The free speed exceeds 0.030 µrad/s on either mirror within one read with probability below 1.28 × 10⁻²⁹. Rice's formula at 10.13 standard deviations costs below 2.270 × 10⁻²³ per differential window. The ideal Poisson calculation costs below 3.07 × 10⁻²⁶ for 4,792 slots. For W words and U=34(32n+2)W mechanical units the union bound is

    53nW × 2.28 × 10⁻²³ + N(1+U) × 10⁻¹²⁰.

The last term uses a 30-standard-deviation wheel guard. For one four-bit word the sum is below 4.834 × 10⁻²¹. This bounds model events. A measured error rate would require evidence for the bath, the initial state, the electronics, force isolation and the absence of drift over the entire run.

## Try to make it fail

The [solver](../experiments/line.py) advances 142 mechanical variables with a matrix exponential, midpoint forces from all tips and spheres, and Gaussian increments with covariance Σ−ΦΣΦᵀ. It shares the [shutter integrator](../experiments/speed.py) with the fork. It sets reference rates evenly across the allowed interval, uses opposing light bursts at the exposure edges and samples photon counts. The simulation injects no additional pointing, gain or torque errors. The active latch relaxes toward zero until the holds start. Its numerical endpoint omits the decayed initial voltage, at most 21 exp(−340) in normalized units. The margin calculation allows the worst initial level at the start of tracking. A missed write lies more than 0.001 rad from its intended level.

| Run | Misses on 15+0+1 | Misses on 3+5+0 | Displays | Wrong final labels |
|---|---:|---:|---|---|
| Nominal | 0 | 0 | 16, 8 | 0, 0 |
| Gravity removed | 76 | 80 | 16, 16 | 8, 9 |
| 100 µs skew with retimed bursts | 180 | 144 | 15, 15 | 31, 24 |

Each row starts from the same thermal draw. Clearing the first nominal word leaves up to 0.13741 µrad of wheel motion in angle. With photon noise disabled, halving the mechanical step from 1 to 0.5 on the same thermal path changes the sampled latch by at most 0.021113 units and the written angle by less than 3 × 10⁻¹³ rad. Long holds mask transient errors. Two simulated words cannot validate rare tails.

One four-bit word uses 140 kg of payload and 58.882 hours. Seventy continuous 10 µW probes would use 148.38 J, excluding supplies, loading and readout. Light crosses the line in 28.4 ns. Neither the rigid support nor instantaneous gravity is justified at arbitrary widths.

**First physical test.** Use two adjacent stations on a driven rail. Record yaw and local tilt separately. Replay the support motion while swapping the hidden weights under the [blind protocol](Controls.md). Vary the location of a dummy load while keeping its total inertia fixed. Reject the rigid model if differential motion exceeds the allowances or if changing the load produces a false mass signal. Measure the gravitational torque of the rail itself. Before extending the rail, repeat at the intended phase length and through a full reload. A successful optical bench alone cannot establish this link.

An alternative [mount design](Mounts.md) gives each station a separate bearing. It tests torsional compliance while assuming fixed centers. Lateral and vertical flexure remain separate measurements.
