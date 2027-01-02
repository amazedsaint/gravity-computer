# When the mirror is part of an elastic bar

A support can keep a mirror quiet under a gravitational disturbance. It can also reverse the optical signal that should move that mirror. Both effects come from stress waves traveling through the same material.

**Model result.** At 2,000 m/s a 2 cm bar with an ideal reflecting face at each end reduces the sampled disturbance from a symmetric pulsed source below 0.000381 displacement units. The response to a short outward force reverses after 10 µs and rings indefinitely. A receiver requiring a positive, decaying impulse response cannot use this bar unchanged.

[SDK](../gravity_computer/bar.py) · [Quadrature and mode checks](../experiments/bar.py) · [Raw numbers](../results/bar.txt) · [Emitter geometry](Bundle.md) · [Optical readout target](Impulse.md)

## Which distance is measured?

Take a uniform, slender, undamped bar from −L to L with L = 0.01 m. A freely falling clock at the center sends a transverse light ray to a massless reflecting face at x = L. The arm is transverse to the gravitational source axis. The light path is in vacuum alongside the bar in the limit of negligible offset. Symmetry fixes the center in the longitudinal problem. Use T = ct in metres, return time T, and reflection time U = T−L to leading order.

Use the [conserved emission and recoil source](Radar.md). At T = −850 m release two opposite pulses, each of energy E per unit, from z = 850 m. They hit resting targets at T = 850 m, leaving them moving at c/2. The clock lies at z = 10 m. Sum identical copies spaced equally around a 0.30 m ring, at fixed total energy. One control unit has A = 4GE/c⁴ ≈ 42.70 nm and E ≈ 1.29 × 10³⁶ J. Subtract the inactive field and work to first order in A.

In harmonic coordinates the free axial displacement along the bar divided by A is ξ = p C, where p = x−ρ cos α and v = x²+ρ²−2xρ cos α for a source at azimuth α. The proper strain per A of an initially resting free congruence is

    e = ∂ₓξ + Hₓₓ/2 = C + 2p² ∂ᵥC + Hₓₓ/2.

Here H = h/A. In synchronous coordinates following this congruence the same e is half the spatial metric perturbation per A. Indeed the first-order change in separation adds the spatial displacement gradient, while the time relabeling contributes no first-order term to the flat spatial metric. The harmonic mixed component Hₜₓ vanishes for this source. Evaluate C separately behind each front and set it to zero ahead. It vanishes on the front, so the first derivative has no delta term. It can have a jump.

For emission use w = T+850, b = 840, R = √(b²+v). For w ≥ R,

    C = −(w−R)/v + (w²−R²)/(4R³),    Hₓₓ/2 = −1/(2R).

For absorption use w = T−850, b = 860 and 2540 in turn. Sum over (k,β) = (2,½), (−1,0), (−1,1). Define q = 1−β², Q(t) = √[(b+βt)²+qv], Δ = w−R and d = β(b+βR)/Q(R). For w ≥ R add

    C = −k(1+β²)/4 [Δ/(R Q(R)) + q Δ²/{Q(R)² [Q(w)+Q(R)+dΔ]}],
    Hₓₓ/2 = kq/[4Q(w)].

The [free-arm derivation](Radar.md) integrates the geodesic acceleration including moving fronts. The code differentiates each smooth interior by an imaginary increment in v and evaluates w−R as w−b−v/(R+b). Each path is split at its own front crossing for each source angle. A single unsplit quadrature can miss structure near the crossing.

## The elastic correction

Let u be additional material displacement relative to the free congruence divided by A. With sound speed ratio a = cₛ/c, longitudinal stress is Young's modulus times A(uₓ+e). Momentum balance with zero initial disturbance, odd motion and zero end traction gives

    u_TT = a² ∂ₓ(uₓ+e),      u(0,T) = 0,      uₓ(L,T)+e(L,T) = 0.

Take a Laplace transform starting before emission. Multiply the transformed equation by sinh(sx/a), integrate by parts, and use the end condition. The boundary strain cancels. The tip response is

    û(L,s) = −∫₀ᴸ cosh(sx/a) ê(x,s) / cosh(sL/a) dx.

Expand the denominator in round-trip delays. At reflection time U the extra displacement becomes

    u(L,U) = −Σⱼ≥₀ (−1)ʲ ∫₀ᴸ [e(x,U−((2j+1)L−x)/a)
                               + e(x,U−((2j+1)L+x)/a)] dx.

Only finitely many echoes arrive by any finite U. A uniform unit step in e gives a ramp −aU until 2L/a, then a return to zero at 4L/a. Relative to the free clock the round-trip radar shift is

    ΔL/A = ½ ∫₀ᴸ [e(x,T−2L+x) + e(x,T−x)] dx + u(L,T−L).

Both light paths acquire the tip displacement, and range is half the round trip. A uniform harmonic strain of angular frequency Ω in inverse metres gives response per unit strain at reflection equal to sin(ΩL)/Ω − tan(ΩL/a)/(Ω/a). Static strain cancels in this particular solution. Resonances occur at ΩL/a = π/2 modulo π. An undamped start can excite persistent oscillations.

## Numerical stress tests

Use 2.1 units and report range in X₀ = 3.549 nm. Sample T = 14 + λc/(2π × 50 kHz) at thirteen equally spaced λ in each interval j ± 0.06 for j = 1,2,3,4. Move a fraction of the twelvefold source to an antipodal pair along the arm, including all its emitted and absorbed legs.

| Sound speed | Symmetric peak | Move 1 ppm | Move 3 ppm |
|---|---:|---:|---:|
| 500 m/s | 0.001910 | 0.009300 | 0.024080 |
| 2,000 m/s | 0.000380 | 0.002317 | 0.006262 |
| 5,000 m/s | 0.000095 | 0.000930 | 0.002600 |

These are sampled maxima. At 2,000 m/s the 3 ppm case fails the 0.005 budget. At lag four with 1 ppm, the free reading is +0.013236 and elastic correction is −0.014690. A quiet final reading can involve two larger contributions.

For four source distributions at the four center times, the free term agrees with an independent harmonic-coordinate clock calculation to 4.3 × 10⁻¹¹. Changing Gaussian path quadrature among 12, 24 and 48 nodes changes the combined reading by less than 1.6 × 10⁻¹². Leaving fronts unsplit changes it by as much as 0.000537. This is a numerical diagnostic. No uniform bound over source profiles, manufacturing errors or repeated shots follows.

## What happens to the desired signal?

Apply equal outward force pulses at both ends so the center remains fixed. Use SI time here. For cross section S, density ρₘ and mechanical impedance Z = ρₘ S cₛ, solve the homogeneous wave equation with prescribed end stress F/S. The odd solution is proportional to sinh(sx/cₛ). Its tip displacement divided by force in Laplace space is

    tanh(sL/cₛ)/(Zs) = [1 + 2Σⱼ≥₁ (−1)ʲ exp(−2jsL/cₛ)]/(Zs).

A short impulse J produces a displacement J/Z, then −J/Z and so on. Each transition is rounded by the cumulative pulse shape. An independent sum of 20,000 odd modes agrees within 0.0001 of a plateau away from transitions. At 2,000 m/s the first reversal is at 10 µs, or lag π. The normalized critically damped target λ exp(1−λ) is +0.199 at lag four. The bar gives −1. There is no reset in this model.

To reach X₀/√3 with perfect reflection requires energy c Z X₀/(2√3) per end. At 2,500 kg/m³ and 2,000 m/s this is 1.536 µJ for 1 µm² and 1.536 J for 1 mm². A 0.03 m light packet lasts about 100 ps. With a cosine-squared intensity the peak strain is about 2.05%, large enough to question linear elasticity. The tiny area does not collect a millimetre beam, and transverse stress cannot equilibrate across a millimetre in 100 ps. Optical damage, mode shape, end inertia, damping, bending, supports and the clock mounting all matter.

**Small bench test.** Measure longitudinal wave speed, end mass and damping of a 20 mm sample first. Apply opposed calibrated low-strain pulses, scan the two tip velocities and center motion interferometrically, and compare the integrated displacement with the predicted reversal at 2L/cₛ. Vary length and pulse duration. An asymmetric single-ended kick excites center motion and serves as a control. This tests the elastic transfer only. The gravitational source, nonlinear field evolution and gravitational re-emission remain unresolved.
