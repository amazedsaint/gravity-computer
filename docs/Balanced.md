# A half-adder with the same exterior for zero and one

Two mass patterns can have the same weight, center of mass and inertia, yet exert different gravitational torques on a neighbor. Place eight identical shells around a horizontal wheel. Alternate heavy and light cores. Turn by +22.5° to store one or −22.5° to store zero. The shells occupy the same set of positions in either state. The heavy cores occupy different positions.

**Nine simulated wheels add two bits and produce two loaded outputs for each result.** A powered optical and electrostatic loop turns the same masses that sensed the inputs into the next sources. All 56 writes across four input words passed two independent mechanical integrations. The intersite data path is Newtonian gravity by construction. No device has been built. Electrical coupling, motion during writing and flexure can still reveal the bit in hardware.

[Operate the half-adder](../examples/balanced.html) · [SDK](../gravity_computer/balanced.py) · [Dynamics and energy](../results/balanced.txt) · [Rational bounds](../results/balance_bounds.txt) · [Lean identities](../formal/Balanced.lean)

## The gate

Each wheel has eight tip centers at a(sin u, cos u) with u = θ+jπ/4, j = 0,…,7. Use a = 0.10 m, pitch d = 0.25 m and masses mⱼ = 0.25+0.20(−1)ʲ kg. Every other tip belongs to a square. In each square both first moments and the product moment vanish. The two in-plane second moments coincide. Rotating about the vertical thus preserves the full inertia tensor about the hub, including the isotropic self inertia of spherical tips. Exchanging the two squares of inserts also preserves it. Each arm carries the same payload throughout writing and sensing. These are statements about the ideal centered assembly. Accelerating it still needs a reaction torque.

For a receiver tip at (xᵢ,yᵢ) and separation vector rᵢⱼ pointing to a source tip, its contribution to the clockwise torque is

    G mᵢ mⱼ (yᵢ rᵢⱼ,x − xᵢ rᵢⱼ,y)/|rᵢⱼ|³.

Sum over all tips on every other wheel. Spherical bodies at least 50 mm apart qualify for the shell theorem if each radius is at most 20 mm. In the weak-field, slow-motion limit the Newtonian potential follows from the Poisson equation. For 0.45 kg at 20 mm, 2Gm/(Rc²) is about 3.3 × 10⁻²⁶. The pitch light time is 0.83 ns. These checks set the scale. They do not prove a finite-delay Einstein–matter model for arbitrary line length.

At receiver angle zero the nearest sender at +π/8 contributes −97.23273 pN m. Reversing its bit reverses the torque. A sender on the other side gives the same law by inversion. With stiffness K = 10⁻⁵ N m/rad, use bias B = 97.23 pN m/K = 9.723 µrad. For input signs s,t = ±1 the nominal drive in units of B is 1−s−t. Its sign is NAND. Use total inertia I = 0.023 kg m² and time in units of √(I/K) = 47.9583 s. Model each rotor by

    θ″ + 2ζ θ′ + θ = command + (sum of gravitational torques)/K + error.

Hold each input through sensing. A clock independent of data sets the command to B for 34 units. Sample the local optical spot and hold its voltage. Write for 34 units and retain that drive until the next instruction. Simultaneous receivers cannot be adjacent. The [split photodiode and differential pair](Torsion.md#where-the-gain-comes-from) give, for focal length 0.5 m and spot radius 0.5 mm,

    y = erf(1000√2 tan(2θ_sample)),     z = tanh(500 y + offset).

Opposed electrode capacitance slopes ±p and voltages V₀(1±z) give torque 2pV₀²z. Use p = 100 pF/rad and V₀ = √[K(π/8)/(2p)] = 140.125 V, for a maximum of 280.25 V. This sets the write command to (π/8)z. Swapping the write leads gives AND. The sensing bias keeps its positive sign in both operations. A single sense electrode with the same slope needs about 1.394 V. The held sign is never decoded in the signal path.

## Four ticks with two actual loads

Index sites from −4 to 4. Prepare every site true except −1 and +1 which hold A and B. Unlisted sites keep their drives. Every operation uses the immediately adjacent pair.

| Tick | AND sites | NAND sites | Values written in increasing site order |
|---:|---|---|---|
| 1 | −2, 2 | 0 | A, P, B |
| 2 | −3, 3 | −1, 1 | A, U, V, B |
| 3 | | −2, 0, 2 | P, X, P |
| 4 | −1, 1 | −3, 3 | C, X, X, C |

Here P = NAND(A,B), U = NAND(A,P), V = NAND(P,B), X = NAND(U,V) and C = AB. At tick three A AND U and V AND B both equal C. At tick four the middle two sites use X AND P = X. The outer pair uses NAND(true,P) = C. Thus the center physically supplies both sum receivers, each under a second load. The carry travels down two separate paths. The two final sum bits happen to have identical companion values. A separate seven-wheel fork varies those companions independently over all 16 words.

| Experiment | Writes | Gravity | Gravity removed | All tips equal | Phase reduced to two units |
|---|---:|---:|---:|---:|---:|
| Half-adder | 56 | 0 errors | 25 errors | 25 errors | 29 errors |
| Independent fork | 80 | 0 errors | 36 errors | 36 errors | 20 errors |

The [direct acceleration solver](../experiments/balanced.py) evolves 72 or 56 spheres with rigid constraints, all pair interactions, drive, damping and optical sampling. The SDK sums site-pair torques with an exact damped substep at frozen midpoint force. The comparison uses critical damping and steps 1, 0.5 and 0.25. Long settling suppresses differences at the samples. Agreement at read times does not certify transients. The direct solver also passes alternating damping ratios 0.96 and 1.04. The largest standard written error is below 0.000022 rad. The smallest signed sample exceeds 0.997 B, with sign taken before any AND lead reversal.

## Why remote wheels stay within budget

The fourth angular harmonic of each pattern is the first one that can carry data. The large isotropic attraction does not twist a centered receiver at zero. To enclose the small difference without subtracting large sampled forces, expand the potential in angular harmonics.

Let x and y be receiver and source angles, ℓ ≥ 1 the separation in pitches. In coordinates with the real axis along the line, a tip at angle x is ia exp(−ix). Normalize the positive attraction potential (the negative of gravitational potential energy) by 4G kg²/(ℓd). For a tip pair the dimensionless kernel is

    1/|1−z| = (1−z)^(−1/2)(1−conjugate(z))^(−1/2),
    z = i a [exp(−iu)−exp(−iv)]/(ℓ d).

Here u and v include the tip angles. Since |z| ≤ 0.8/ℓ, both derivatives through order two converge absolutely. At degree k = n+m choose i of n and j of m factors from the sender. Write s = i−j and r = n−m−s. Each mass average gives M(h), equal to 1 for multiples of eight, 4/5 for other multiples of four and 0 otherwise. The phases from the imaginary unit and the sender minus signs cancel on surviving terms because n−m and s are multiples of four. Conjugate terms combine into cos(rx+sy). In pN m the coefficient of each ordered term before differentiation is

    (1067.888/ℓ) (1/(10ℓ))ᵏ
      × binom(2n,n) binom(2m,m) binom(n,i) binom(m,j) M(r) M(s).

Differentiating in x gives −r sin(rx+sy). At x = 0, y = π/8 the sine is 0 or ±1. Far from the receiver omit every s = 0 term at x = 0. For derivative bounds use absolute multipliers |r|, r² and |rs|. At one side beyond the nearest wheel, summing ℓ^(−k−1) from two onwards costs at most (1+2/k)/2^(k+1).

The [integer and fraction calculation](../experiments/balance_bounds.py) sums through degree 120. Before harmonic filtering, the central binomial convolution is the coefficient of (1−z)⁻¹. Including the two choices of tip in each factor and derivatives gives a degree majorant of 1068 k² (4/5)ᵏ even for each one-sided far sum. From h = 121 the tail is at most

    1068 (4/5)ʰ (5h²+40h+180) < 0.000157 pN m.

Consequently the total absolute gravitational torque is below 532 pN m for every angle, and its derivative in receiver angle is below 2950 pN m/rad. A nearest sender derivative costs less than 932 pN m/rad. At zero receiver angle all remote sites on both sides together contribute less than 0.27 pN m. This bound includes arbitrary motion of distant sites.

## An interval that survives writing

Start from rest at zero. Use the [damped impulse envelope](Torsion.md#how-closely-must-the-damping-be-tuned) independently at each site with constant ζ in [0.96,1.04]. The signed integral is one, absolute integral at most M = 1.00005 and tail at most F(t) = (1+0.75t) exp(−0.75t)/0.75². Take K = 10⁷ in pN m/rad and b = 97.23 pN m. Require inputs within 0.001 rad of their labels. Allow 0.15 b of other sense torque, 0.04 B of angle error, offset at most 0.1 and 0.00025 rad of other write and hold error in equivalent command.

The total drive magnitude is below 0.394 rad. After 17 sense units the angle magnitude is at most 0.394 F(17)+M(532+1.15b)/K < 0.0001. Compare the sample with a constant nominal signal over the entire past. Two neighbors including calibration cost 2(0.003+0.932) pN m. Add 0.27 for distant sites and 0.295 for receiver motion. Earlier times and initial history are bounded by H = (532+4b)F(17)+0.4 K F(34). The signed measured sample divided by B is at least

    1 − [M(1.87+0.27+0.295+0.15b)+H]/b − 0.04 > 0.784.

Even using 0.77 B, the argument of tanh exceeds 11 in magnitude. The write deficit from saturation is below 10⁻⁸ rad. The total error after 34 write units, and during subsequent valid hold, is at most

    M(0.00025001+532/K)+0.8 F(34) < 0.00031 rad.

This closes the induction for any finite legal program with the stated holds and error budgets. Smooth noncolliding pair forces give a unique mechanical trajectory between command changes. The [Lean checks](../formal/Balanced.lean) cover finite algebra, the half-adder and the tail recurrence. The series and dynamical arguments are analytic. No guarantee about unlimited analog retention follows.

## Energy, time and history

At fixed command c the actuator work is K c Δθ. Sum across sites and phases. Viscous heat is K times the integral of 2ζθ′² in mechanical time. The remaining energy is spring, kinetic and mutual gravitational potential. The direct solver closes this balance within 1.4 × 10⁻¹⁶ J numerically for the half-adder. Preparation and four ticks cost about 35.47 µJ of net mechanical work, of which 28.53 µJ becomes heat and 6.94 µJ remains. This excludes shutdown and all electrical conversion losses. Returning to rest requires discharging the stored energy and reinitializing the local controls.

One written spring stores 0.771 µJ. Its energy relative to the spring at the bias angle is about 1.63 × 10⁹. This compares two deflections. The gain comes from the local supply. At 10 µW per sensor, nine continuous probes alone consume 1.32 J over 4.08 hours including preparation. The span is 2 m between hubs and the payload is 18 kg. Holding one sample over three phases takes 4,892 s. For a 1 µF hold and 5.17 mV droop, the total leakage must be below 1.06 pA. Stored true guards need their own supply. Samples, discharge paths, support reactions and heat carry information. The final bits do not distinguish 01 from 10 and no recoverable radiation history has been demonstrated.

## What to measure first

Use two independently suspended wheels with 20 mm outer-radius grounded shells, restrained supports and separate stationary shields. A 1 mm aluminum wall is about 13 g. A 437 g tungsten core has radius about 17.6 mm. The 10 mm minimum gap between exteriors must also accommodate shielding and tolerances. Survey all centers, inertia, support modes and electrode clearances. A 280 V drive needs current limits, interlocks and independent safety qualification. The [two-balance planning budget](Torsion.md#first-laboratory-test) excludes machining and qualification of the eight-tip assemblies.

For a calibration fixture hold the receiver at zero and command both source endpoints. Independently interchange heavy and light squares on the source and receiver. For each configuration measure the endpoint odd torque with the [drift and sham controls](Controls.md). Multiply each torque by the three signs of angle, source contrast and receiver contrast and average over the eight combinations. This isolates the product of mass contrasts. The predicted component is −72.06873 pN m at 25 cm and −12.03992 pN m at 30 cm. Changing the receiver pattern alone need not simply reverse the torque. Equal source tips give zero at the endpoints but −42.41 pN m at +0.2 rad during motion.

A 1% test of the triple reversal requires total correlated error below 0.721 pN m. At 280 V, 0.0184 fF/rad of parasitic capacitance slope consumes this allowance. In the unscreened monopole model alternating charge patterns tied to both mass contrasts can imitate the entire coefficient with 17.24 pC per tip of opposite sign between sites. Check charge, magnetic response, tilt and drive leakage. A core exchange changes a spoke load by 3.92 N. Limiting its static shift to 10 µm requires a stiffness scale of 392 kN/m. The balanced design fixes rigid moments. The elastic response remains unmeasured. Test blinded sham exchanges, vary pitch, clamp the source, and repeat with both children loaded. A passing logical table alone cannot establish gravitational attribution.
