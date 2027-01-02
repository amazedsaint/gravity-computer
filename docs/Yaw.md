# Can a moving support write a false bit?

Moving a source twists its support. The next receiver sees both gravity and an apparent torque from the accelerating support. In a seven-wheel simulation this corrupts 10 of 80 writes. Put a spherical torsion bob above each wheel. It feels the same base acceleration and has no gravitational torque about its own center. Read the difference. With matched suspensions all 80 writes pass. Disabling gravity then spoils 36.

[Try the experiment](../examples/reference.html) · [Trajectories and controls](../results/yaw.txt) · [Rational bounds](../results/yaw_bounds.txt) · [Run the checks](Reproduction.md)

See the [thermal calculation](Thermal.md) for a continuous-time noise model and its experimental tests.

## What moves

~~~text
       1        U        A        1        B        V        1
                                  P
                         L    ←   P   →    R
                ¬L   ←   L                 R   →   ¬R
       └──────── common base on a yaw spring and damper ─────┘
          Each station has a separate coaxial reference.
~~~

Prepare the first row, sense and write P = NAND(A,B), then L = NAND(U,P) and R = NAND(P,V), then the two outer loads NAND(1,L) and NAND(R,1). All seven wheels remain coupled throughout. The diagram shows intended dependencies. There is no shield against other wheels. Each operation has a 34-unit sense and a 34-unit write. Preparation and clearing each take 34 more. External loading starts each word. Clearing sets the commands and voltage targets to zero for one phase. It leaves mechanical memory and loses the logical record unless we save it separately.

At hub i, located at 0.25(i−3) m on a horizontal line, the eight masses alternate 0.45 and 0.05 kg. Relative tip coordinates are (x,y) = 0.1(sin a, cos a) m for a = θᵢ + jπ/4. Sum G m m′(y Δx − x Δy)/distance³ over every tip and each external mass, with displacement toward the source. Include the gravity of each 2 kg, 5 cm radius homogeneous spherical bob centered 25 cm above its hub. A sphere outside another body acts as a point at its center here. Its orientation drops out of the potential. Its torsional inertia is 0.002 kg m². Any asymmetric optics or mount must be budgeted separately.

A neutral wheel feels −97.23273 pN m from a nearest neighbor at +π/8, with the sign reversed at −π/8. Add b = 97.23 pN m for NAND. Wheel stiffness K = 10⁻⁵ N m/rad, inertia I = 0.023 kg m² and bias B = b/K = 9.723 µrad give a time unit √(I/K) = 47.9583 s. The sequence takes 3.624 hours. Frame inertia J = 10 kg m² includes 7 kg m² from the orbital motion of the 28 kg tip and reference masses. It excludes their local spins. The frame is rigid with one ground spring and damper. All local actuators react on it.

## From angular momentum to the optical signal

Use relative wheel and bob angles θᵢ,rᵢ, frame yaw ψ and physical kinetic energy

    2T = J ψ̇² + Σ [I(θ̇ᵢ+ψ̇)² + 0.002(ṙᵢ+ψ̇)²].

The gravitational potential is unchanged by turning the entire line. In the total momentum balance, orbit and spin torques from gravity cancel. In dimensionless time let s denote differentiation, D = (s+1)², Dᵢ = (s+λᵢ)², E = s²+0.05s+0.01, μ = I/J and ν = 0.002/J. Use zero initial data. The normalized force uᵢ includes command angle, gravitational torque divided by K and disturbances.

    D θᵢ = uᵢ − s²ψ                    Dᵢ rᵢ = −s²ψ
    E ψ = −s² Σ [μ(θᵢ+ψ) + ν(rᵢ+ψ)].

At λᵢ = 1 the difference obeys D(θᵢ−rᵢ) = uᵢ exactly. Gravity still depends on the physical angles θᵢ. Use two opposing optical reflections to deflect a ray by twice the angle difference. With measured difference q, normalized voltage h = V/(51.7 mV) and errors |e| ≤ 0.2, |δ| ≤ 0.1, the [powered track and hold](Carry.md) has

    0.1 h′ = target + e − h
    sensing     target = clip(500 erf(1000 √2 tan(2q)), −20, 20), command = B
    holding     target = 16 tanh(h+δ), command = (π/8) tanh(h+δ).

Prepare h at ±16. The schedule changes the local connection, with no bit test in the feedback. Assume up to 0.15b extra torque while sensing and 0.00025 rad equivalent extra command in hold and clear. The measurement allowance after reference mismatch is 0.02B. These are design requirements.

The two-reflection law assumes an ideal measurement of the difference. A [separate design with two split detectors](Readout.md) subtracts currents instead and bounds the nonlinearity of that subtraction. It uses the same mechanical guards and clock.

## Bounding the moving frame

Introduce a virtual reference Dv = −s²ψ. First match all the rates. Eliminating the base gives

    v = μ H Σ uᵢ,     H = s⁴/(D P),     P = D E + α s²(2s+1),     α = 7(μ+ν) = 0.0175.

Use the integral of absolute impulse response, including any instantaneous mass. Write H as (s²/D²) h₀/(1+α h₀ a), with h₀ = s²/E and a = (2s+1)/D. The norm of a is 1+2 exp(−2) < 1.28. The impulse of h₀ is a unit atom minus

    exp(−0.025t)[0.05 cos(ωt) + (0.00875/ω) sin(ωt)],   ω² = 0.009375.

The sinusoid envelope gives norm below 5.14 including the atom. The first factor has impulse exp(−t)(t−t²+t³/6). Its polynomial has second moment 2 under the unit exponential density. Cauchy–Schwarz and the geometric series give ‖H‖₁ < 8.3.

The long tail matters more. Sign brackets give two roots −f,−g of P with f in (0.88178356,0.88178357) and g in (1.15408936,1.15408937). The remaining pair −l ± iw satisfies 2l = 2.085−f−g and l²+w² = 0.01/(fg), so l > 0.0245 and w > 0.09603. Bound the residues p⁴/[(1+p)²P′(p)] by products of root separations. Each fast residue is below 220 in magnitude and each slow one below 0.000547. The pole at −1 gives just −1/[α(s+1)²]. Integrating those envelopes after t = 17 gives less than 0.030. The [rational audit](../experiments/yaw_bounds.py) uses lower Taylor sums for positive exponentials.

Allow independent constant |λᵢ−1| ≤ d = 0.0001 with critical damping. Then rᵢ = (D/Dᵢ)v. Put L = 1−d. Expand D/Dᵢ−1 in s/Dᵢ and 1/Dᵢ. Its norm is bounded by

    m = 4d/(exp(1)L) + (2+d)d/L² < 0.000348.

Each change in the frame equation contains the factor (s²/D)(D/Dᵢ−1), up to sign. Since s²/D = 1−a, feedback on v has norm at most ε = 5.14·7ν(1+1.28)m/(1−α·5.14·1.28) < 0.00000644. Thus |v| ≤ 7μ·8.3·0.394/(1−ε) < 0.05266 globally. After 17 units of constant ideal command, subtract that command over the whole past using H(0) = 0. Allow 0.786 rad for past changes and 0.00048 for the actual deviations. Then

    |v| ≤ 7μ(0.786·0.030 + 8.3·0.00048) + ε·0.05266 < 0.00045.

During the final unit of sensing the last 16 units obey this tighter bound. For the older history integrate [2d(1+λᵢt)+(2+d)dt] exp(−λᵢt) from 16 to infinity and multiply by the global peak. Adding m times the late bound gives |rᵢ−v| < 0.155 µrad < 0.02B. The numerical model stores one shared reference for equal rates. The bound allows distinct rates.

## Closing the sign argument

The [tip bounds](Balanced.md) give 532 pN m for total torque and 2950 pN m/rad for its receiver derivative. The local ball contributes zero torque. Each foreign ball has zero torque at neutral by reflection. At distance at least dⱼ = √[(0.25j−0.1)²+0.25²] m, bound both torque and derivative by summing

    2 Σ(j=1…6) 66.743 · 4 (0.1/dⱼ² + 0.02/dⱼ³) < 1700

in pN m and radians. The two terms differentiate the lever and the force using the inverse-distance Hessian norm 2/dⱼ³. Thus 2232 and 4650 suffice. With F(t) = (1+t) exp(−t), the impulse tail of 1/D, the bounds on θᵢ = v + uᵢ/D are

    neutral after 17    0.00045 + 0.4 F(17) + (2232+1.15b)/K < 0.0007
    held after 34       0.00045 + 0.8 F(34) + 0.00048 < 0.001 from its level.

Use K = 10⁷ in pN m/rad. Nearest sender errors plus calibration cost 1.87 pN m, remote tips 0.27. With both read allowances the signed sample in units B during the last unit exceeds

    1 − [1.87+0.27+4650·0.0007+0.15b+(2232+4b)F(16)+0.4 K F(33)]/b − 0.04 > 0.7544.

The beam stays in the monotone range there. Use only 0.74B, the cubic lower estimate for erf and ten electrical time constants from worst signed voltage −21. Signed h exceeds 11.27. At h of signed magnitude 11 the feedback points inward. Saturation costs less than 0.786 exp(−21.8) < 10⁻⁸ rad. This justifies the held error budget by induction, starting with the externally prepared values. It assumes the stated force and optical bounds at all required times.

## Falsify it on the bench

The [absolute momentum solver](../experiments/yaw.py) uses Cartesian sums, adaptive DOP853 and an ideal sampled voltage. The [relative solver](../gravity_computer/yaw.py) uses continuous feedback and predicted midpoint forces. For matched differential reads the largest write discrepancy falls from 1.98×10⁻⁶ to 5.31×10⁻⁸ rad as the step falls from 1 to 1/8. Frame readings alone lose all five writes on 0111 and 1011 in A,B,U,V order. The frame-only write discrepancy persists near 0.00764 rad. A final sample and a finite-bandwidth latch can disagree. Slowing the reference to 60% fails 16 writes. Four alternating words per initial condition pass 320 writes with subtraction. Clear leaves up to about 15 µrad in that test.

The ideal sampled model uses about 18.50 µJ net mechanical work, mostly dissipated, with energy balance residual below 1.71×10⁻¹⁷ J. Fourteen continuous 10 µW beams would consume 1.83 J before electronics. Travel time across 1.5 m is 5 ns, negligible on the assumed clock. The bob compactness 2Gm/(Rc²) is about 6×10⁻²⁶. This is a Newtonian model with rigid constraints, without a relativistic error certificate.

1. Suspend one wheel and bob. The matched bob spring and drag are 8.696×10⁻⁷ N m/rad and 8.341×10⁻⁵ N m s/rad. The modeled frame values are 4.348×10⁻⁵ and 0.01043 in the same units. Drive measured base rotation, record both channels, fit the complex transfer and deliberately detune the bob. Reject the model if the residual exceeds the read allowance under replayed reaction loads.
2. Measure the differential noise spectrum. Independent equilibrium twists predict √[kBT(1/K+1/Kᵣ)] ≈ 72 nrad at 300 K and 36 nrad at 77 K. The 194 nrad allowance is only about 2.7 thermal standard deviations at room temperature. A deterministic error budget needs separate evidence over the run duration.
3. Add one source. Blindly reverse its location and both mass contrasts, then run sham exchanges. The triple-odd prediction is −72.07 pN m at 25 cm and −12.04 at 30 cm. Apply the [stray-force controls](Controls.md) before attempting the loaded fork. Frame flexure, stray gravity of the frame, asymmetric mirrors, ground torque, translation and active reset transients need measured limits. The calculation alone cannot identify the observed force.
