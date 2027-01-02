# When the sign is right and the wheel is wrong

A wheel that reads one should turn to +π/8. Suppose it stops a degree short. The operator sees the right sign. The next receiver feels a different pull.

In a seven-station simulation with soft, lightly damped mounts, **all 80 signs pass and all 80 angles miss** the specified tolerance of 0.001 rad. With stiffer, damped mounts all 80 writes pass both tests. Removing gravity while leaving all the springs connected spoils 36. The model allows the local supports to turn independently. Their centers are pinned. It does not include tilt or bending of a common floor.

[Try the calibration](../examples/mounts.html) · [All readings](../results/mounts.txt) · [Rational checks](../results/mount_bounds.txt) · [SDK](../SDK.md#measure-a-mechanical-leak)

## A design with one bearing per station

~~~text
         reference       reference       reference
             |               |               |
           wheel    pull   wheel    pull   wheel
             |               |               |
           mount ─ spring ─ mount ─ spring ─ mount
             |               |               |
       spring + drag   spring + drag   spring + drag
           ground          ground          ground
~~~

Use seven centers spaced 25 cm apart. A torsion wheel carries eight masses at 10 cm radius, alternating 450 and 50 grams. Its two levels ±π/8 exchange the heavy and light positions. A receiver near neutral feels about −97.23 pN m from a neighboring one and +97.23 pN m from a zero. Its stiffness K=10⁻⁵ N m/rad gives one pull B=9.723 µrad. A positive bias B makes the net sign implement NAND.

Prepare the line as 1, U, A, 1, Bᵢₙ, V, 1. Write the parent P=NAND(A,Bᵢₙ) in the middle, let the two adjacent wheels write NAND(U,P) and NAND(P,V), then let each drive an outer load. The two companion bits vary independently. There are five writes in each of 16 trials. Each of preparation, sensing, writing and clearing lasts 34 mechanical units of √2300 seconds. The eight phases take 3.624 hours.

Every wheel has spin inertia I=0.023 kg m². Above each wheel suspend a spherical 2 kg torsion reference at height 0.25 m with inertia 0.002 kg m². Model the local support inertia J=I by a homogeneous thick spherical shell centered 0.75 m above each hub. Its inner and outer radii are 8 and 10 cm. Integrating the squared axial distance gives J/M=(2/5)(R⁵−r⁵)/(R³−r³), hence mass 4.17361 kg. Each hub, suspension and detector turns with its own mount. The wheel and reference are free to turn relative to it. The shells are ideal inertia and gravity models. A real shaft, access openings, springs, electrodes and optics need their own mass and torque audit.

| Component | Design value |
|---|---:|
| Ground torsion spring | 0.1 N m/rad |
| Ground viscous drag | 0.09592 N m s/rad |
| Spring between adjacent mounts | 0.005 N m/rad |
| Tips, references and support shells only | 57.22 kg |
| Continuous light at 10 µW per mirror per trial | 1.83 J |

The mount can transmit a signal mechanically because the motor reacts on it. Testing whether this changes a bit requires two angle conventions. Newtonian gravity sees the **absolute** angles of the masses. The optical detectors see angles **relative to the local mount**.

## Reaction and reference subtraction

Write absolute angles as w for the wheel, b for the reference and ψ for the mount. Set θ=w−ψ and r=b−ψ. Let s denote differentiation in mechanical time. Use a fixed critically damped reference rate λ within 0.0001 of one, possibly different at each site. Let c denote the local motor command, g the external wheel torque in units of K and e an external mount torque in those units. Put ρ=2/23. With fixed hub centers and ideal bearings, the wheel and reference equations and the sum of the three angular momentum equations give

    s²w = c+g−(2s+1)θ
    s²b = −(2λs+λ²)r
    [(s+100)² + 500 L] ψ = g+e−s²w−ρs²b.

Here (Lψ)ᵢ sums ψᵢ−ψⱼ over adjacent mounts. The motor reaction disappears in the sum. The wheel gravity remains because its force is external to the local assembly. Horizontal reactions at the pinned centers carry no moment about their own axes. Spherical bodies have no gravitational spin torque.

For zero initial forced motion define

    Aλ=(2λs+λ²)/(s+λ)²,   Cλ=1−Aλ,    A=A₁,   C=C₁,   D=(s+1)².
    w=(c+g)/D + Aψ,       b=Aλψ,
    θ=(c+g)/D − Cψ,       r=−Cλψ.

Matched subtraction cancels any local yaw acceleration from θ−r. The physical w in the force law still moves. For nonmatching references, set F=(s+100)⁻². Elimination gives

    (1+P)ψ=F[g+e−C(c+g)],    P=500FL+(sF)(sA+ρsAλ).

P acts on all sites. It is unrelated to the parent bit.

## How much motion can get through?

Use the maximum row sum of absolute impulse masses including any atom. The norm of L is at most four, that of Aλ at most 1.28 by scaling time and hence that of Cλ at most 2.28. The impulse of F is t exp(−100t). The norm of sF is 2/(100 exp(1)). Since

    sAλ=2λ−3λ²/(s+λ)+λ³/(s+λ)²,

its norm is at most 6λ. Thus ‖P‖<0.25. The geometric series for (1+P)⁻¹ is stable with constants independent of line length.

Use also the norm with weight exp(t/2). Bound sF by integrating (1+100t)exp(−99.5t), giving less than 0.0202. For sAλ and Cλ use the absolute coefficients and replace each pole decay λ by λ−0.5 in the integral. This gives weighted ‖P‖<0.47 and ‖Cλ‖<9.01. The weight lets us bound the whole response after time T by exp(−T/2) times the weighted norm. This matters because the mount can be moving quickly during a write.

### Include the gravity of the support

The [tip and bob sums](Line.md#close-the-mechanical-and-optical-bounds-together) give 1800 pN m and 4800 pN m/rad for torque and derivative including all distant sites. For each shell j pitches away let dⱼ²=(0.25j−0.1)²+0.75² in metres squared. Spherical symmetry lets us use the external point field. The receiver derivative from both sides is bounded by

    4 M × 66.743 Σ (0.1/dⱼ² + 0.02/dⱼ³) < 1067 pN m/rad.

The terms differentiate lever arm and force. Sum through j=100, then integrate the decreasing majorants with dⱼ≥0.249j from 100. At every multiple of π/4 reflection cancels shell torque. The nearest zero is within π/8. The coaxial shell gives zero identically. Total torque and slope therefore stay below 2220 and 5900 in these units. The drive and optical assemblies are outside this spherical idealization.

### What provides the rest of the wheel inertia?

The 2 kg of tips contribute 0.020 kg m² through their orbital motion. If each tip is a solid sphere of radius 20 mm, their self inertias add 0.00032 kg m². One way to supply the missing 0.00268 kg m² is a coaxial 0.486316 kg shell of the same radii as the mount shell, 0.75 m **below** the hub and rigidly attached to the wheel. Seven add about 3.40 kg to the table. The nominal trajectories specify the total wheel inertia and omit this optional mass from the force solver. We can allow its field as a bounded disturbance.

For a foreign shell at center distance d from the hub expand the inverse distance to a tip in Legendre polynomials with ratio 0.1/d. Each term of degree k has angular harmonics only through order k. Fourfold symmetry kills the derivatives through degree three. The derivative of a degree k trigonometric polynomial of supremum at most one is bounded by k by Bernstein's inequality. Thus the remaining series costs at most 4(0.1/d)⁴/(1−0.1/d)² times the original inverse distance factor. With height h=0.75 m the sum of d⁻⁵ down one side is bounded by integrating from zero, giving 8/(3h⁴). Use 0.5 kg, both sides and the 2 kg tip mass. The [rational calculation](../results/mount_bounds.txt) bounds the added torque by 0.60 pN m. The local shell contributes zero. This layout assumes ideal axial attachment. Shaft mass, flexure and changes to the center of mass need a separate budget.

### From turning to sensing

Allow |e|≤0.00001, equivalent to 100 pN m. Use the 2220 pN m bound on gravity, a local drive disturbance up to 0.15 × 97.23 pN m during sensing and 0.00025 rad equivalent otherwise. The drive disturbance reacts on the mount. An extra external wheel torque must be charged to both budgets. In particular, allow the ballast torque by adding it in units of K to both c and e. This leaves the motor reaction unchanged and uses up to 0.60 pN m of each allowance. Include the small feedback saturation loss in the 0.00048 bound on deviations of c+g from its current ideal command. Then |c+g|<0.394 and

    |ψ| ≤ (0.000222+0.00001+2.28 × 0.394) / [10000(1−‖P‖)] < 0.000120 rad.

By the [reference mismatch calculation](Yaw.md#bounding-the-moving-frame) the norm of Cλ−C is below 2.28 × 0.000348. Thus the mismatch costs less than 96 nrad, within 0.02B.

Take free absolute wheel and relative wheel angles within 1 µrad throughout. The tail of 1/D is (1+t) exp(−t). Add 1.28 times the forced mount bound to absolute w and 2.28 times it to relative θ. From 17 units into sensing, absolute w stays within 0.0004 rad, and a neighbor held for at least 34 units stays within 0.00065 rad of its level. The same held bound applies at the write endpoint. Both relative optical angles stay within ±700 µrad in the read window, using the free differential allowance 0.075B and pointing budget of 97.23 nrad per mirror.

With b₀=97.23 in pN m, T(t)=(1+t)exp(−t), the signed gap before pointing in units B exceeds

    1−[1.87+0.27+5900 × 0.0004+0.15b₀+(2220+4b₀)T(16)+0.4 × 10⁷ T(33)]/b₀
      −0.02−0.075 > 0.7086.

Here 1.87 and 0.27 cover the two held neighbors and arbitrary remote tips. Use the last 16 units for the small neutral angle and the earlier history for the tails.

For the rate, differentiate the mount response and subtract the ideal command of the current phase over the entire past. This is allowed because the differentiated transfer has zero integral. The recent input to C has residual at most 0.00048. Older changes are below 0.786. Use the weighted norm on the entire older cascade. A bound on either mount contribution to relative velocity is

    2.28 × 0.00736/(1−‖P‖) × (0.000232+2.28 × 0.00048)
    + 9.01 × 0.0202/0.53 × (0.000232+9.01 × 0.786) exp(−16.5).

Add the receiver's s/D response with mass 2/exp(1) and tail 33 exp(−33). The [rational evaluation](../experiments/mount_bounds.py) bounds both forced speeds by 4.3 µrad/s.

## Thermal and photon guards

Start the forced part at rest and the free part in the 300 K stationary viscous bath. Use relative coordinates θ,r,ψ. At each site the inverse mass is Q=diag(1,11.5,0)+uuᵀ with u=(1,1,−1). The mount spring block is 10000 I+500 L and its drag block 200 I, where I here denotes the identity matrix. The local wheel and reference entries are 1 and ρλ² for spring and 2 and 2ρλ for drag. Put a=kBT/K. The stationary position and velocity covariances are a times inverse stiffness and aQ. Thus free w has variance at most 1.0001a and velocity variance a. The relative wheel has variance a and velocity variance 2a. The differential statistics are unchanged from the [bath calculation](Thermal.md).

For each relative mirror the velocity variance, Brownian variance rate and drift variance are below 5.2 × 10⁻¹⁵, 1.91 × 10⁻¹³ and 2.3 × 10⁻¹¹ in mechanical units. Only one diagonal mount-spring block enters a local drift variance since Q is block diagonal by site. Use the [continuous-speed proof](Speed.md#check-the-speed-between-samples) with 512 subdivisions of each final unit. The free speed exceeds 0.030 µrad/s with probability below 4.09 × 10⁻²⁸ per mirror pair and read. Rice crossing bounds at 30 standard deviations cover both wheel guards. Include the differential and counting allowances as in the [line calculation](Line.md#what-probability-does-this-argument-control). The model risk per initialized five-write fork is below 1.15 × 10⁻²².

Using just 0.695B and 5 µrad/s, the [shutter comparison](Speed.md#from-angle-to-a-write) with 0.8 µs skew and the specified photon, illumination, pointing and gain limits reaches signed voltage above 10.41539 in units of 51.7 mV. Feedback maintains ten. This supplies the next neighbor's held level, closing the induction from externally loaded ±16 voltages. The estimates also imply bias-only writes on these events if all gravitational torques vanish. They cover the idealized linked mounts for a legal finite clock. A real bearing need not obey the assumed thermal or reaction laws.

## Which failures did the computer catch?

The [simulation](../experiments/mounts.py) uses absolute angles in a 42-state system, stationary increments of the free linear bath, midpoint forces and the timed exposures of the seven-wheel fork. The reference rates span 0.9999 to 1.0001. All fourteen spherical bodies contribute to the gravity of the 56 tips. The angular velocities below are sampled in the final windows. The control changes the ground rate Ω in mechanical units, sets the link stiffness to 5% of the ground stiffness and varies the bare damping ratio ζ. Only the nominal design has the analytic guarantee above.

| Ω | ζ | Gravity | Wrong signs | Missed levels | Peak read speed in µrad/s |
|---:|---:|---|---:|---:|---:|
| 100 | 1 | On | 0 | 0 | 0.00491 |
| 100 | 1 | Off | 36 | 36 | 0.00491 |
| 1 | 0.02 | On | 0 | 80 | 80.89 |
| 0.3 | 0.02 | On | 36 | 80 | 31.82 |
| 2 | 0.02 | On | 0 | 0 | 0.02812 |

The table uses step 1/8, photon noise and speed maxima rounded up. At Ω=1 every sampled signed latch exceeds 12 while absolute angle error reaches 0.01777 rad. At Ω=2 the peak mount angle outside the read can still reach 0.04248 rad. The sufficient bounds are conservative. With mean currents, refining from 1/8 to 1/16 changes the worst individual latch comparison by less than 0.001366 nominally and 0.005573 at Ω=1. The coarse steps underresolve the fast initial support transient. The analytic envelopes protect the interval between samples.

## How to test one joint

Drive site 3 of seven with sinusoidal command amplitude π/8 and angular frequency 2πf in SI units. Measure site 4. Use spherical dummy payloads with matched inertia to eliminate the rotating mass pattern. Check their static gravitational field separately because matching inertia alone can change that field. Latch feedback is disconnected. For uniform λ and s=2πif√2300, the plate matrix has diagonal base

    Z = s²+2ζΩs+Ω²+s²(A+ρAλ)

plus kL with k=Ω²/20. Starting at the free end with D=Z+k, replace D twice by Z+2k−k²/D. The symmetric halves now present the same impedance at the motor. The neighbor amplitude is

    ψ₄ = [−C(π/8)/(Z+2k−2k²/D)] k/D,      θ₄−r₄ = (Cλ−C)ψ₄.

At 5 mHz and uniform λ=1.0001 the SDK predicts 1.13348 µrad of neighboring mount motion and only 0.087022 nrad of differential leakage. The Ω=1, ζ=0.02 control gives 90.8774 nrad. Exact matching gives zero in the model. A real measurement at the nominal leakage would require substantial averaging. The relevant rejection threshold for the logic budget is 0.02B or 194.46 nrad under the prescribed command histories.

Start with two mounted dummy wheels and the same joint, measuring each transfer independently. The seven-site numbers require the complete line or equivalent measured end loads. Record both absolute angles against an external autocollimator, both detector currents and mount yaw. Sweep 1 to 100 mHz. Fit stiffness and loss using the entire complex transfer. Inject deliberate detuning before seeking a null. Repeat through full clock transitions and with a changed load. Correlated translation, floor tilt, excess yaw leakage or thermally driven resonances outside the guard invalidate the calculation. Only then restore the alternating masses and perform the [blinded mass exchanges](Controls.md). A successful dummy test alone cannot identify gravity.

[Leveling the wheel](Leveling.md) quantifies a separate risk even with stationary bearings. The weight of a slightly unbalanced wheel can exceed the entire gravitational pull from the next station.
