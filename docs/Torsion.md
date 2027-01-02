# Gravity between identical gates

**The test is whether gravity carries the bit to both children and each child becomes the same kind of source.** One horizontal torsion balance can play both roles. First it twists a few microradians in the gravitational field of its neighbors. A local powered actuator then turns those same masses by about 0.2 radian. Their new gravitational field acts on the next balances.

This gives a conditional construction in a Newtonian model with clocked analog electronics. Gravity performs the signed addition between sites. Optical sensing and electrostatic torque provide local restoration and gain. We derive a tolerance that works for any finite line in this model. No physical apparatus has been tested. In particular, isolation of the moving hardware at the required torque level remains an experimental question.

[Try the seven balances](../examples/torsion.html) · [SDK](../gravity_computer/torsion.py) · [Continuous simulations](../results/torsion_check.txt) · [Bounds and circuits](../results/torsion.txt) · [Lean identities](../formal/Torsion.lean)

**Attribution matters.** A [charge-only model](Controls.md) passes the same 80 writes without gravitational interaction. The bench protocol includes an internal mass exchange and independent limits on electrical and mechanical pickup. [Try those controls](../examples/controls.html).

## One experiment that can fail

~~~text
site              −3      −2      −1       0      +1      +2      +3
prepare            1       U       A       ·       B       V       1
read and write                     A ───→  P  ←─── B
read and write             U ───→  L  ←──  P  ──→  R  ←─── V
read and write     1 ───→  S  ←──  L               R ───→  T  ←─── 1
~~~

P = NAND(A,B). L and R take P and independent companions U and V. S and T invert L and R. Every arrow denotes a gravitational interaction between the same moving bodies used for reading and writing. All other gravitational forces remain in the calculation. Neighbors stay powered while a receiving site moves. A fixed clock tells each site when to sense and write. The electronics at different sites exchange no data.

The [independent calculation](../experiments/torsion_check.py) evolves 14 spheres in seven pairs. All 80 writes over the 16 possible inputs have the expected sign. The largest angular error is 0.0000388 rad. The smallest signed sensing displacement is 5.22 µrad. Repeating with no intersite gravity and the same bias gives 36 wrong writes. Reducing the sensing interval to one mechanical time unit gives 16. These are numerical controls with ideal parts. They do not establish the absence of an electrical or mechanical path in a laboratory.

## From a pair of spheres to NAND

Place the centers at jd along a line. Each vertical fiber supports two uniform spheres of mass m at opposite ends of a horizontal arm. Relative positions are ±a(sin θ, cos θ). Positive θ runs clockwise from the transverse direction. True means +0.2 rad and false means −0.2 rad, each within 0.001 rad. Use the following design.

| Quantity | Value |
|---|---:|
| m, d, a | 1 kg per sphere, 0.20 m pitch, 0.10 m half arm |
| Torsional stiffness K, assumed total inertia I | 0.00001 N m/rad, 0.0215 kg m² |
| Critical damping 2√(KI), time unit √(I/K) | 0.000927 N m s/rad, 46.368 s |
| One sensing or writing phase | 24 units, 18.55 minutes |
| Nominal nearest torque, bias torque | 6.1575 × 10⁻¹¹ and 6.1737 × 10⁻¹¹ N m |
| Bias angle B | 6.17373 µrad |

The leading slow-motion, weak-field Einstein equation gives the Poisson equation for the potential. With g₀₀ = −(1+2Φ/c²), the trace-reversed 00 source gives ΔΦ = 4πGρ and the geodesic acceleration is −∇Φ. Newton's shell theorem makes separated spherical masses exact point sources in this approximation. The maximum angular range used below leaves at least 0.158 m between centers on adjacent balances. For tungsten, a 1 kg sphere has radius about 23.1 mm. The pitch light time is 0.67 ns, compared with 1113 s per phase. A single sphere's 2Gm/(Rc²) is about 6.4 × 10⁻²⁶. These scales justify a terrestrial weak-field target. A proof for the complete apparatus in general relativity is absent.

For two sites separated by k pitches let θ and φ denote receiver and sender angles. In units of d the separation between their tips i,j = ±1 is

    r = (k,0) + [j(sin φ,cos φ) − i(sin θ,cos θ)]/2 .

Differentiating −Gm²/(d|r|) gives the generalized torque in units U = Gm²/d,

    T(k,θ,φ) = Σᵢⱼ i (cos θ,−sin θ)·r / (2|r|³).

At θ = 0, moving the sender's upper sphere right makes an upper neighbor to the right more distant, reducing its pull. A left neighbor instead gets closer, increasing its pull to the left. Both give a **negative** torque for a positive input. The full expression is even in k and odd in φ at zero receiver angle. A positive sender gives −0.1845136773 at either nearest site.

Write Ω = U/K and B = 0.185 Ω. In mechanical time the equation is

    θ″ + 2θ′ + θ = command + Ω Σ T + disturbance .

During sense the command is B. For ideal signs s,t = ±1 the nominal drive in bias units is 1−s−t. It is positive for 00, 01 and 10 and negative for 11. The following calculation keeps the other neighbors and the motion of the receiver.

## How much disturbance can the line tolerate?

Assume all cells start at rest at angle zero. A site may sense only while its two neighbors hold valid signals. Simultaneous sensing sites are nonadjacent. The geometry and critical response are idealized. Charge all additional torque to the indicated phase budgets. The [rational checks](../experiments/torsion.py) enclose the following constants.

**Keep every angle inside 0.21.** While in this box, tip separations are at least |k|−0.21. Set Sₚ = Σₖ≥₁(k−0.21)⁻ᵖ. First term plus the declining integral gives total absolute torque below 4S₂ < 12, and total absolute receiver-angle derivative below 4(S₂+S₃) < 24. For the derivative use the operator norm 2/|r|³ of the inverse-square field gradient. Even with drive error the write command has magnitude at most 0.20025. The causal kernel h(u) = u exp(−u) for u ≥ 0 is positive with mass one. The full drive is below 0.201. Convolution precludes a first exit, and smooth interactions away from collision give unique continuation in this finite mechanical model.

**Nearest inputs.** Put l = sin φ/2 and

    H(X) = X/[X²+(1−cos φ)²/4]^(3/2) − X/[X²+(1+cos φ)²/4]^(3/2).

For k > 0, T(k,0,φ) = [H(k+l)−H(k−l)]/2. Alternating trigonometric series and integer square roots enclose T(1,0,0.2) between −0.184514 and −0.184513. The source derivative magnitude is at most (1−|l|)⁻³+(1+|l|)⁻³ < 2.13 in the input intervals. This follows by bounding each tip gradient at its own horizontal distance. Bias mismatch and both 0.001 rad errors together cost less than 0.029 bias units.

**All other rotors.** The derivative in X of the derivative in z of X/(X²+z)^(3/2) has magnitude at most 6/X⁵ for X positive and z nonnegative. The two z arguments in H differ by at most one. Integrate over X from k−0.105 to k+0.105. Both sides together cost at most

    1.5 Σₖ≥₂ [(k−0.105)⁻⁴−(k+0.105)⁻⁴] / 0.185 < 0.256 .

Sum k = 2 to 5 and bound the rest before division by 1.26/[4(5−0.105)⁴]. No cancellation between remote bits is needed.

**Finite waiting time.** The kernel mass beyond t is J(t) = (1+t) exp(−t). Allow parasitic torque up to 0.15 B K in sense. After 12 units the angle magnitude is at most 0.201 J(12)+12 Ω+1.15 B < 0.0005. Its effect on the torque in the last 12 units is below 24 × 0.0005/0.185 < 0.065 bias units. For the first half use the coarse torque bound. The discarded history and nominal comparison cost at most (12/0.185+2) J(12)+0.202 J(24)/B < 0.006 bias units. A sample error of at most 0.04 B then leaves a signed input of at least

    1−0.029−0.256−0.065−0.15−0.04−0.006 > 0.44 bias units.

## Where the gain comes from

A mirror deflects the local probe by twice the angle. For a Gaussian spot of intensity radius w = 0.5 mm and focal length f = 0.5 m, integrating the two detector halves gives the normalized photocurrent difference

    y = erf[√2 f tan(2θ)/w].

Sample only at the end of sense. Hold the voltage locally while this rotor is the output. An ideal matched transistor differential pair has currents proportional to exp(±V/(2V_T)). Its current difference divided by its tail current is z = tanh[V/(2V_T)]. Choose V/(2V_T) = 500 y + offset with |offset| ≤ 0.1. At 300 K, 2V_T is about 51.7 mV. A gain of 25.85 V per unit optical contrast is needed near the operating point. The response can clip beyond the useful range if it preserves the stated saturation. This is an analog amplifier with a physical power supply. No software decision occurs on the path.

Use opposing constant-overlap-gradient electrodes with capacitance slopes ±p and voltages V₀(1±z). The torque at fixed voltage follows from coenergy,

    τ = p [V₀²(1+z)²−V₀²(1−z)²]/2 = 2pV₀²z.

With p = 100 pF/rad and V₀ = 100 V, τ/K = 0.2z. Swap the drive leads under a program bit to obtain AND. For sense, disable this high-voltage drive and apply only 1.111 V to one positive electrode for the small bias. The transition must stay within the disturbance budget.

The minimum signed sample gives a differential-pair argument above 4.2 using erf(u) ≥ (2/√π)(u−u³/3) for small positive u. The tanh deficit in angle is below 0.0001 rad. Allow another 0.00025 rad of equivalent command error including hold drift and torque disturbances. After 24 write units the total angular error is below

    0.00035 + 12 Ω + 0.41 J(24) < 0.00076 rad.

The same bound holds while the command is held. It is inside the 0.001 rad input interval. This induction covers every finite legal program under the deterministic assumptions, including back-action from both moving children. It makes no probability guarantee for unlimited time. Optical absorption, discharged capacitors and damping baths carry history. No reversible record or radiation-only history channel has been established.

## How closely must the damping be tuned?

Too little damping lets a rotor overshoot. Too much lets the stored position survive into the next sample. **A clock of 34 mechanical units per phase tolerates any fixed damping ratio from 0.96 to 1.04 at each site** under the same torque and readout assumptions. The ratios can differ. Hold the inputs throughout sensing. The phase times are lower bounds for settling, subject to the upper limit imposed by voltage retention.

Replace the damping coefficient 2 in the equation by 2ζ. Each impulse response h has signed integral one. Below critical damping it is exp(−ζt) sin(bt)/b with b = √(1−ζ²). Above critical damping use sinh(bt) with b = √(ζ²−1). At equality use t exp(−t). Errors of unknown sign require an absolute integral. For an oscillatory response the lobes alternate with area ratio q = exp(−πζ/b). Summing the signed and unsigned geometric series gives

    ∫ |h| = (1+q)/(1−q) < M = 1.00005,     q ≤ exp(−3.14 × 0.96/0.28).

For the nonnegative kernels the integral is one. Use |sin x| ≤ x and sinh x ≤ x exp(x) for x ≥ 0. Since 1.04−√(1.04²−1) > 0.75, all kernels have magnitude at most t exp(−0.75t). Their absolute tail beyond t is at most F(t) = (1+0.75t) exp(−0.75t)/0.75².

The global cap follows from M(0.20025+12 Ω) < 0.201. After 17 units of sensing the angle magnitude is at most 0.201 F(17)+M(12 Ω+1.15 B) < 0.0005. Compare with a constant nominal input over the whole past. The nearest, distant, residual and nuisance contributions sum to at most (0.029+0.256+0.065+0.15)M bias units. Thus

    signed sample / B ≥ 1−0.500 M−0.04−(12/0.185+2) F(17)−0.202 F(34)/B > 0.455,
    write error ≤ M(0.00035+12 Ω)+0.41 F(34) < 0.000751 rad.

The [rational calculation](../experiments/damping.py) uses a positive Taylor sum to bound exponentials from below. The [Lean identity](../formal/Torsion.lean) checks the algebra of the flow determinant. The kernel proof is analytic. The SDK applies the exact damped flow over each substep with gravity evaluated at a predicted midpoint. A test compares the unforced propagator to a matrix exponential.

**Stress test.** Choose either sign of each of four errors relative to the desired output. Apply 0.15 B in equivalent sense torque divided by K, 0.04 B of sample error, 0.1 of differential-pair offset and 0.00025 rad of write error. Use the same four relative signs at each write. The desired sign sets only these test disturbances. The physical control path receives the measured angle. Across 16 combinations, 16 words and five writes per word, both endpoints gave 1,280 correct writes each. At ratio 2, 320 writes failed. [Halving the step](../results/damping.txt) preserved the counts. An [independent 14-body integration](../results/damping_check.txt) reproduced all counts and passed the alternating 0.96 and 1.04 layout. Success for ratio 1.04 even at 24 units illustrates that the sufficient clock bound can be conservative.

**Cost and calibration.** A tick lasts 52.55 minutes. Three phases require about 4,730 seconds of retention, giving at most 1.09 pA leakage for 1 µF and 5.17 mV of drift. To test this range, fit small torque steps and releases from both stored positions, with the drive and readout active. Compare the measured impulse response, integral and tail with the envelopes above. Ringdown fits alone can miss slow support modes. The proof assumes linear damping with a fixed ratio and leaves feedback delay, additional modes and drift untested.

## Programming, routing and an obstruction

A line with fixed NAND orientation alone is inadequate. Complement the meaning of every odd site. Every even update is now OR and every odd update is AND. Holding and writing constants are monotone too. Thus a fixed schedule computes functions that are monotone after the input and output sign changes. XOR cannot be realized on two independent single-rail bits. A program-controlled swap of local electrode polarity supplies the additional operation. The program is independent of the input word.

Store registers four pitches apart, with true guards. Alternate odd and even receiving sites. Each receiver either performs AND or NAND of its immediate neighbors or is commanded true. For two registers at offsets −2 and +2 about their midpoint, the following schedule exchanges them. Omitted active sites in this region are commanded true.

| Tick | AND sites | NAND sites |
|---:|---|---|
| 1 | −1, 1 | |
| 2 | −2, 2 | 0 |
| 3 | −3, 3 | −1, 1 |
| 4 | −4, 4 | 0 |
| 5 | −3, −1, 1, 3 | |
| 6 | −4, 0, 4 | −2, 2 |
| 7 | | −3, −1, 1, 3 |
| 8 | | −2, 2 |

After tick 4 the three values are A, A XOR B, B. Two parallel XORs finish the exchange. A stored bit elsewhere moves one place away from the active pair using AND with a true guard, then returns. The [SDK](../gravity_computer/torsion.py) also gives four-tick copy and NAND schedules that preserve the left operand. The [continuous exchange](../results/torsion.txt) runs all four words with 13 coupled balances and refines the mechanical step twice. The smallest sample exceeds 0.84 bias units. This is a dynamical check of the schedule.

With enough blank registers, move the first operand to the end by exchanges, copy it into a blank, bring the second original next to this copy and replace the copy by NAND. Repeating compiles a finite Boolean circuit. The adder uses nine NAND operations per bit including carry. For X = A XOR B and carry C, the sum is X XOR C and carry out is NAND(NAND(A,B), NAND(X,C)). The [Lean identities](../formal/Torsion.lean) check exchange, full-adder arithmetic, the torque geometry, voltage identity and arithmetic margin. The analytic kernel and error arguments are separate.

The time column uses critical damping and 24 mechanical units per phase, about 37.09 minutes per tick. The 34-unit damping allowance gives a longer tick of 52.55 minutes.

| Operand bits | Input pairs tested | Sites | Clock ticks | Sensed writes | Ideal time excluding setup |
|---:|---:|---:|---:|---:|---:|
| 1, carry in zero | 4 | 53 | 440 | 5,795 | 11.33 days |
| 2 | 16 | 97 | 1,088 | 26,340 | 28.03 days |
| 3 | 64 | 141 | 1,944 | 68,499 | 50.08 days |
| 4 | 256 | 185 | 3,008 | 139,136 | 77.49 days |

These are **Boolean replays of individual site updates** under the interval result. The exchange operation has a separate dynamical test. The table counts discrete updates in the compiled programs. The [dedicated eight-tip adder](Carry.md) uses a different schedule, geometry and powered hold. Its 35-wheel time integration includes all four digits and both incoming carry values. The four-bit row spans 36.8 m between end sites and uses 370 kg of spheres. The compiler keeps all intermediate results and demonstrates reachability. A scalable laboratory design would need both error control and more economical routing.

## First laboratory test

The deliberately small target is one driven source and one receiver. A seven-site device can then test two live children and two downstream loads. [Westphal et al., Fig. 1 and Methods](https://arxiv.org/abs/2009.09546) measured gravitational coupling using a torsion balance, a modulated source, optical lever, vacuum and conductive shielding. Their 90 mg scale, resonance and averaging protocol differ from these design values. Their observations do not certify this apparatus.

1. Suspend two opposed, surveyed 1 kg nonmagnetic tungsten spheres on a stiff, balanced horizontal frame. Target I = 0.0215 kg m² including mounts. Two spheres contribute about 0.02043 kg m². For a circular fused silica fiber 1 m long with shear modulus 31 GPa, K = πµr⁴/(2L) gives radius 120 µm. A 2.1 kg load puts about 458 MPa of static tensile stress on it. Fracture, clamps, torsional creep, bending and the lowest extra resonance require testing with a captive support and rated enclosure. The design is not a load rating.
2. Place cells on separate vibration-isolated bases in grounded vacuum housings. Aim below 0.001 Pa, monitor tilt, and isolate the sensor optically and electrically from the neighboring clock and drive. Place grounded screens between cells. Keep high-voltage conductors shielded, current limited and interlocked. The torque limit has to be measured with the actuators operating. Passive or local feedback damping must reproduce the measured kernel to the budget. The simulation assumes exact critical damping.
3. Start with a 10 µW probe at 1064 nm, a split photodiode, a differential current amplifier, a local track-and-hold and a matched pair. At one second integration about 5 × 10¹³ photons arrive before efficiency losses. The ideal contrast noise scale is 1.4 × 10⁻⁷, roughly 4 × 10⁻¹¹ rad near zero. The allowed total sample error is 0.247 µrad or 0.247 µm of spot motion. The ideal 300 K equilibrium angular RMS is 0.0204 µrad. A viscous damper at that temperature gives a one-sided torque noise amplitude √(4kBT·2√(KI)) near 3.9 × 10⁻¹² N m/√Hz. These are noise scales. A hard bound on the filtered position error over an entire run needs measured spectra, tails and a failure criterion.
4. Use a local voltage hold before saturation. The offset allowance is about 5.17 mV at 300 K. Holding that accuracy for 2226 s on 1 µF would require leakage below 2.32 pA including amplifier current. In alternating operation the read value must be held through its own write and the next sense and write, up to 3339 s, tightening this to 1.55 pA. Temperature drift, acquisition time and switching feedthrough share the allowance. Long idle gaps require refresh or a separate retention proof.
5. Calibrate the capacitance slope with a guarded sector electrode and measure torque versus angle and voltage in both polarities. At 0.2 mm gap, the ideal parallel-plate area derivative for 100 pF/rad is about 0.00226 m²/rad. Each write stores 0.2 µJ in the spring. A 100 pF electrode at 200 V stores 2 µJ and charging from zero through a resistor costs 4 µJ. These illustrative costs omit fringing, conversion loss and control supplies. A continuously powered 10 µW optical probe alone consumes 22.3 mJ per tick per site. At an illustrative 1 W per site, 185 sites for 77.49 days would consume about 344 kWh before vacuum, isolation and cooling. Measure rail currents and discharge losses. The actuator supplies the gain.
6. Allow a planning range of USD 5,000–25,000 for two rotors, fibers, local optics, drives, vacuum parts and metrology with shared laboratory equipment. This excludes labor, safety qualification, floor preparation and instrument purchases. Obtain quotes after measuring fiber strength, magnetic response and electrode stability. Do not extrapolate a working device from this budget.

**Decisive controls.** First record the free response and ringdown. Move the source between ±0.2 rad with the receiver held in sense. The expected odd response is 6.16 µrad per sign, about 12.3 µrad peak to peak. Reverse signs in a blinded sequence, vary pitch and fit the full four-sphere distance law. Include every moving mount in the gravity model. Repeat the same electrical waveforms with an azimuthally symmetric source of matched mass and inertia and with the source mechanically fixed. Vary shield grounding, charge and vibration independently. No laboratory switch turns off gravity. The symmetric source removes the intended angle-dependent gravitational signal while preserving important nuisance paths.

Reject the operating point if residual sense torque exceeds 9.26 × 10⁻¹² N m, if the sampled signed margin falls below 0.44 B, or if any held position leaves its ±0.001 rad interval. The torque limit corresponds to a differential horizontal force of about 93 pN at a 0.1 m lever. An unmatched 1 kg moving mass only a metre away can matter. Repeat with both children connected, arbitrary remote positions and worst-case prior states. Measure with independent logging outside the signal path. A passing truth table without the isolation controls would not establish gravitational communication.

## The separate radiative route

A [retarded calculation with absorption](Recoil.md) tests a gravitational pulse and its interaction with a mechanical receiver. The torsion network uses a changing near field and powered material actuators. It does not demonstrate computation in vacuum, gravitational radiation as a reusable energy source or a proof of full Einstein–matter evolution.
