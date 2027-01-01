# What does gravitational focusing buy a logic gate?

The [central-pump experiment](Adaptive.md) found a warning of trapping even with the two input waves erased. A displaced pump tests whether the timing can be changed. Four questions have to be answered separately. Do the fields arrive together? Do they stay in a regular region? Does the signed interaction reach both output modes? Can those modes switch two more gates?

The studies below motivate specific checks. The deductions about the launch geometry and NAND signs are for this experiment. The OpenAI links point to manuscript statements. We have not independently proved those results.

## 1. Delay the pulse without encoding a bit in the geometry

[Baumgarte, Gundlach and Hilditch, *Critical collapse of vacuum spacetimes*](https://arxiv.org/pdf/2606.27431v2#page=4) construct Nakamura waves using trace-free, divergence-free extrinsic curvature on conformally flat maximal data. Section II B explains why this solves the momentum constraint and leaves a scalar elliptic equation for the conformal factor. Their Appendix A, equations A3 and A6, distinguishes incoming and outgoing seed functions. A shift of the center of a curvature packet alone does not select the incoming part.

In the [constraint calculation](Constraints.md) write the free tensor as P = aL + bR + U for input signs a,b = ±1 and a fixed pump U. The Hamiltonian source contains

    |P|² = |L|² + |R|² + |U|² + 2ab L:R + 2a L:U + 2b R:U.

Here A:B is the sum of componentwise products in the flat conformal metric. Test all three contractions **pointwise**. A zero integral can hide positive and negative cross terms. The elliptic solve can then transmit a sign into the initial metric far from the inputs, invalidating a travel-time argument that starts the sign at a compact support.

A complete spherical shell intersecting radii between 0.5 and 2.5 meets the unit data balls centered at x = ±1.5. Overlap would require checking tensor orthogonality. Two half-radius balls centered at z = ±D with D > 0.5 avoid that problem. Their center-to-data distances are √(2.25 + D²) > 1.5, and their mutual distance is 2D > 1. Pump reversal preserves the conformal source for these disjoint seeds. Erasing a pulse changes the source and requires a fresh constraint solve.

### Two controls from the flat linear limit

The unbounded three-dimensional flat wave equation with initial displacement zero and initial velocity f has solution t times the spherical mean of f on the radius-t sphere about the observation point. Apply this componentwise to the first-order transverse traceless metric perturbation with f = −2P, using the [initial data and gauge](Harmonic.md). At the origin the integration sphere meets a data support only for t in [0.5, 2.5] and a pump support only for t in [D − 0.5, D + 0.5]. The smooth seeds vanish at tangency. Thus for D ≥ 3 there is no time of simultaneous nonzero direct linear signals there, even though the [causal futures](TimingSDK.md) eventually overlap. Curvature, nonlinear terms, other observation points and finite boundaries can change this conclusion.

There is a second obstruction even inside the allowed time window. In the [seed formula](../experiments/localized/constraints.py) the vector v is odd and d is even under inversion about a packet's center. Their symmetrized product is odd. Two translated copies of the same polarization with equal signs therefore sum to a field odd under inversion about the origin. The pump contribution to the linear metric perturbation and its time derivative vanishes there at every time. Reversing one pump makes the sum even, removing that cancellation without guaranteeing a signal. Compare both sign choices at equal initial mass. Also measure gradients and a finite target volume. A zero central value need not eliminate an interaction.

### A signed calibration at the origin

Take one positive, half-radius pump centered at z = +D with amplitude factor 2p and the difference polarization (Tₓ − Tᵧ)/√3 used in the [displaced launch](../experiments/localized/delayed.py). Turn off the other packets. Let μ be the cosine of the polar angle about z. At radius t, in the packet's scaled coordinates, put

    Z = 2(tμ − D),     s = 4(t² + D² − 2tDμ),     L = max(0,1 − s).

Writing the other two scaled coordinates as X,Y, the xy component of Tₓ is −Z[2L⁸ − 8L⁷(Y² + Z²)] and that of Tᵧ is Z[2L⁸ − 8L⁷(X² + Z²)]. Subtract, use X² + Y² + Z² = s, and divide by √3. Only xy and yx survive azimuthal averaging. For |t − D| < 1/2 this gives

    F(μ,t) = 4 Z L⁷(−1 + 3s + 2Z²) / √3
    μ₀ = (t² + D² − 1/4)/(2tD)
    J(t) = t ∫ from μ₀ to 1 F(μ,t) dμ
    hₓᵧ/p = −2J(t),     Kₓᵧ/p = J′(t).

Here h is the linear metric perturbation and K = −∂ₜh/2 in the unit-lapse, zero-shift linear limit. The factor 1/2 from the spherical mean has been included. The moving lower endpoint contributes zero since L vanishes there. On this interval F is a polynomial of degree at most ten in μ. Integrate the monomials exactly or use six-point Gauss–Legendre quadrature on the clipped interval. A change of variable gives a distance law. Set s = 4(t² + D² − 2tDμ). Then t dμ = −ds/(8D), Z = (t² − D² − s/4)/D, and the integral over s runs from 4(t − D)² to 1. At t = D the lower limit is stationary, Z = −s/(4D) and its time derivative at fixed s is 2. Thus

    √3 Kₓᵧ/p = (1/D) ∫₀¹ (1−s)⁷ [−1 + 3s + 3s²/(8D²)] ds
             = (1 − 80D²)/(960D³).

The first three moments of (1−s)⁷ are 1/8, 1/72 and 1/360. For D > 1/2 the magnitude strictly decreases, since its derivative is (3 − 80D²)/(960D⁴). Moving the pump outward therefore changes the reference amplitude as well as the arrival time. The [matched control](TimingSDK.md#match-the-central-amplitude-at-two-distances) corrects the reference amplitude in the continuum linearization.

The scaled first-order values at t = D are

| D | √3 hₓᵧ / p | √3 Kₓᵧ / p |
|---:|---:|---:|
| 1 | −173/126720 | −79/960 |
| 5/4 | −272/309375 | −124/1875 |
| 3/2 | −131/213840 | −179/3240 |

With signs c at −D and d at +D multiply the table by d − c. This origin test uses the vacuum linearization, with the conformal factor changing only at second order in amplitude. Compare a grid sequence approaching the **same point** as p decreases. A finite ball average or a strong-field measurement has a different target. Run `python3 experiments/localized/flat_delay.py` for [rational integration and an independent Cartesian quadrature](../experiments/localized/flat_delay.py) of the K prediction.

## 2. Resolve arrival, focusing and trapping separately

[Christodoulou, *The Formation of Black Holes in General Relativity*, Theorem 17.1](https://arxiv.org/pdf/0805.3880v1#page=588) gives sufficient conditions for trapped spheres from short vacuum pulses on characteristic data. One condition involves integrated shear energy along every generator, together with a smallness condition on pulse length depending on regularity. This motivates recording angular distribution and pulse duration alongside total mass. It supplies no threshold in the amplitude units of these compact Cauchy data. Failure of a sufficient condition cannot establish dispersal.

[OpenAI, *Vacuum gravitational collapse III*, lines 154–186](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L154-L186) describes a high-frequency vacuum sequence on a finite slab with closed spatial slices. Beam displacements converge to those of a massless Vlasov background. Away from the vertex and conjugate points the **averaged squared shear** includes the background Ricci focusing term. The comparison concerns a particular limiting sequence. To test focusing in one finite launch, supplement [individual rays](Rays.md) with neighboring trajectories and a transported transverse frame. Measure the beam area and shear as well as arrival. A signed waveform can reverse phase while leaving a squared magnitude unchanged.

[Andersson, Mars and Simon, *Local existence of dynamical and trapping horizons*, Theorem 1](https://arxiv.org/pdf/gr-qc/0506013v2#page=1) obtain a smooth local hypersurface foliated by marginally outer trapped surfaces under a strict stability hypothesis. Their [Lemma 2](https://arxiv.org/pdf/gr-qc/0506013v2#page=3) relates that condition to a positive principal eigenvalue of the outward stability operator. A marginally outer trapped surface requires vanishing outgoing expansion. Our [candidate rule](Horizon.md) additionally requires a negative ingoing margin. Its radial offsets at 0.96 and 1.04 times the fit test two finite deformations. They do not determine that eigenvalue. A stronger check would evaluate the normal variation of the expansion at several step sizes, track the principal eigenpair under angular refinement, and repeat on a second slicing. This is still a local test.

[OpenAI, *Vacuum gravitational collapse VI*, lines 224–269](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L224-L269) reports a family with singular emitters in which a black region exists for some settings without any closed weakly future-trapped surface. Those developments differ from the regular channel sought here. Even in the numerical experiment a missed surface leaves the outcome unresolved. Test regular dispersal, outward propagation and arrival at the receivers directly.

## 3. Challenge a claimed critical gain

[Baumgarte et al., *Critical phenomena in the collapse of gravitational waves*, Figures 1–3](https://arxiv.org/pdf/2305.17171v1#page=2) report agreement among three numerical codes while observing family-dependent threshold behavior. Their Figure 2 compares proper-distance slices and outgoing null slices. The Nakamura study above also finds alternating curvature maxima on the axis and in the equatorial plane in Figures 12–13. Track several maxima, label them by physical distances and clocks, and repeat with another evolution formulation. Agreement between CPU and GPU builds of a shared kernel tests implementation consistency. It leaves errors in the common equations possible.

[Suárez Fernández, Baumgarte and Hilditch, *Comparison of linear Brill and Teukolsky waves*, Sections III–IV](https://arxiv.org/pdf/2111.04752v1#page=6) find that higher multipoles cancel for a special Brill seed, while its linear quadrupole still differs quantitatively from the Teukolsky example. Compare a known weak-wave case using a gauge-invariant linear multipole and compare the actual launched tensor. Matching a multipole label alone provides little protection against a change in waveform. Fit no power law until both sides of a transition are controlled. A curvature exponent would still describe curvature, whereas a gate requires a particular signed port coefficient.

## 4. Measure the complete transfer and exercise the next gate

[OpenAI, *Vacuum gravitational collapse IV*, lines 206–255](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L206-L255) describes prescription of a homogeneous quadratic coefficient on a projected spectral space at fixed inflow. The statement explicitly leaves nonlinear invariance of that finite-dimensional space unnecessary. For our encoding a = (−1) to the power of the left bit and b likewise for the right bit. The desired output sign is

    Y = (−1 − a − b + ab)/2.

Thus a quadratic return containing ab in two components would address only one of four coefficients per port. For measured tensors X and a fixed child template T, compute the four averages of X, aX, bX and abX over the four words. Their targets in units of εT are −1/2, −1/2, −1/2 and +1/2. This follows by summing the products of the four sign patterns. Check [the full residuals](Diagnostics.md) as well as these projections, including phase, timing and unobserved modes that may reach another gate.

[Ballarini et al., *All-optical polariton transistor*, Figures 2–3](https://doi.org/10.1038/ncomms2734) give a useful experimental distinction. Figure 2 measures intensity gain at switching. Figure 3 tests whether polaritons from one site switch a second site 40 µm away, with the original control overlapping only the first site. The material interaction supplies no vacuum coupling law. The transferable idea is the control experiment. Verify that each child can switch on a direct launch, isolate the parent input from both children, then let only the actual outgoing waves drive them. Check all 16 choices of the two parent bits and the two independent child operands, with no decoded replacement. A separate [history and energy audit](Critical.md) remains necessary.
