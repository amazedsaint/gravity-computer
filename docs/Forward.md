# What happens when the angle shrinks with the bandwidth?

A fixed crossing loses signal as the packets narrow. Bring the signal close to a pump direction and an intermediate gravitational field becomes large. Can that change the conclusion?

**The selected cubic amplitude can stay of order one at fixed input norms.** Four incoming vacuum packets give two such terms. A sharp limiting inequality prevents unlimited gain from closing a gap between two angular half-planes. What survives is consistent with a gravitational phase shift. It is not a proof that a finite-amplitude device extracts energy.

[Integer bounds](../results/forward.txt) · [Propagation and readout](PhaseReadout.md) · [Finite-delay measurements](../results/retarded.txt)

## Finite delay at a fixed-angle crossing

First distinguish a contribution from a pole from the actual retarded signal. In the [two-receiver geometry](Cubic.md) test the fifth-order radiation in the two specified circular modes. Use spatial offsets scaled by ε = 0.0001 and the Gaussian with smooth cutoff between radii 8 and 9. Take receiver time τ = d/ε, longitudinal position −τ n_R and displacement σ e_R/(4ε), where σ = ±1. This places the receivers half an inverse width apart. Both signs of the delay have pulse overlap.

For subtotal P near −R put ρ = |P_space| and l = (P₀+ρ)/ε. The five-leaf harmonic residual is B + F G where B omits just the parent metric field, F includes the full tensor at the join, and

    ε G = [1/(l−i0) + ε/(ρ−P₀+i0)] / (2ρ).

The [calculation](../experiments/resonance/retarded.py) integrates the delta part at zero, the principal value from the odd difference of the smooth densities at opposite l, and the nonsingular half-wave together with B. It solves the four conservation equations and the prescribed l on five normal axes by Newton correction. With Q the five linearized rows, the normal direction is g = Qᵀ(QQᵀ)⁻¹ e₅. The linear Gaussian along l has standard deviation 1/|g|. Subtract that tangent model, integrate its pole by the error function, and sample the residual on 13 tangent coordinates. Include the nonlinear Jacobian and cutoff. This gives the following complex weighted pairings divided by ε⁴.

| Side | d | Half jump | Principal value | Regular | Sum |
|---|---:|---:|---:|---:|---:|
| − | +1 | −2515.36+0.35i | −2149.80+0.49i | 3.03+2.13i | −4662.13+2.97i |
| + | +1 | −2528.32+0.33i | −2242.38+0.46i | −2.48+1.76i | −4773.19+2.55i |
| − | −1 | −2515.36−0.35i | 2272.28+0.43i | 2.20+1.55i | −240.88+1.66i |
| + | −1 | −2528.32−0.34i | 2211.69+0.47i | −2.69+1.91i | −319.32+2.04i |

Three scrambled Sobol runs with 16 antithetic pairs give standard deviations under 0.38 for the totals. Increasing the normal quadrature from 12 to 24 points changes the first run's components by less than 10⁻⁹. These are numerical controls. They do not certify sampling, tails, all possible chart branches or the nonlinear remainder.

## A forward vacuum channel with two outputs

Use phases exp(i(k₀T+p·x)), k₀ = |p| on positive halves, adding the conjugate halves for reality. Write p = (δX, z + δq), where X has two components and z is ±1. Let S,D be near z = +1 and H₋,H₊ near z = −1. The output Rσ comes from the signed sum S−D+Hσ. Use the same projected x-seed screen on each leg. Take 0 < δ ≤ 10⁻⁴ and center each scaled spatial box at q = 0 with the following transverse coordinates.

| Half | S | D | Hσ | Rσ |
|---|---:|---:|---:|---:|
| X center | (6,0) | (−6,0) | (−6,12σ) | (6,12σ) |

Every box has half-width one in all three scaled components. Use constant plus polarization spectra on the boxes, each of unweighted norm one, and the same form of test on Rσ. Normalize the inputs finally in N(a) = ‖ |k₀|a ‖₂. The output pairing uses |k₀|A and an unweighted unit test. Its **modulus exceeds 0.09 on each side** at all these widths.

1. Time and longitudinal momentum require net signed counts a+b = 0 and c+d = 1 for S,D and the two H inputs through order three. Transverse x then requires 12a−6 = 6. Transverse y fixes the H label. The center gaps exceed all box errors. No lower order or repeated count contributes.
2. Let t = (S−D)² in the Minkowski metric. It is strictly positive by opposite x directions and at most 204δ² by the spatial differences. Separate the singular numerator F by inserting the quadratic residual on S,−D into the quadratic residual with H. Retain all other connections in the regular term B. The [directed interval calculation](../experiments/resonance/forward.py) gives 7 < F+tB < 9 after projection on the entire product of boxes. The zero-width numerator at equal S,D has 16 exactly checked screen entries. They give 8 if the S,D components match and the H,R components match, zero otherwise.
3. Eliminate p_R by spatial conservation and solve the scaled frequency equation for q_D. Its linear part is 2(q_S−q_D). Each squared transverse offset is at most 50 for S,D and 218 for H,R. Rationalizing the square root bounds the combined error by 536δ/[2(1−3δ)] < 0.03. For |q_S|,|q_H| ≤ 0.98 a root lies within 0.015 of q_S, placing both q_D and q_R inside. The derivative is negative with magnitude at most two, so the reciprocal Jacobian is at least one half.
4. The four measures, conservation deltas and normalized profiles give δ²/64. The four transverse intervals contribute an overlap integral (16/3)² from integrating (2−|x|)² twice. No cancellation can occur outside the retained longitudinal subbox. The modulus is at least

       π × (7/204) × (1/2) × 1.96² × (16/3)² / [64(1+2δ)³] > 0.09.

This is a coefficient at prescribed normalization. Scaling each incident wave by λ scales it by λ³. The four inputs have separate carriers and the two readout bands are distinct. Matching a coefficient to a large input by extrapolating this law would neglect the other orders.

## A sharp limiting bound without an inverse gap penalty

Consider all spectra in lab spatial balls of radius r ≤ 0.002 around +z for S,D and −z for H. Require that a great circle separates the angular supports of S and D into opposite hemispheres. The output test may use the entire ball of radius 3r. The trilinear norm of the signed free scattering term in N is below 127 and **tends to 4π³ as a supremum** when r tends to zero. Here the directions of the incident waves may vary within those balls.

Write ω for frequency and n for its unit direction. The [exact helicity bound](Cubic.md#a-uniform-bound-over-all-screens) is s³/(2tu), where s = −(S+H)², u = (H−D)² and t = ω_S ω_D |n_S−n_D|². Bound s by 4(1+r)² and u below by 4−8r. Fix n_S,n_D. Convert to unit data using ω²a in dω dΩ for S,D and ωa in d³p for H. The frequency-weighted output cancels the outer inverse frequency. This leaves a weight at most (1−r)⁻³ after removing the two radial factors in t.

Apply Cauchy–Schwarz on the four conservation deltas to (S,H) and (D,R). To integrate the complementary pair, eliminate p_R and then ω_D, or p_H and then ω_S. The time derivatives are 1−n_D·n_R and 1−n_S·n_H, both at least 2−32r². Each is monotone in the sense required for uniqueness of the root, since the time sum along a fixed angular ray has nonnegative derivative everywhere and strictly positive derivative on the support.

Stereographic projection from a point of the separating circle maps the hemispheres to half-planes. The two square roots of the area Jacobians exactly cancel the chord denominators, leaving |X−Y|⁻². Write the normal coordinates as x>0 and −y<0. Convolving in the tangential direction costs π/(x+y). The remaining kernel 1/(x+y) costs π by the Schur weight x⁻¹ᐟ². With the outer π the bound is

    π³ [4(1+r)²]³ / [2(4−8r)(1−r)³(2−32r²)] < 127.

This defines the separated operator up to contact by density. Overlapping spectra with nonzero overlap at zero transfer can give a logarithmic divergence. This estimate does not remove that ambiguity.

A different question survives full overlap. The [probe energy calculation](Transfer.md) pairs reciprocal scattering events before removing the angular cutoff. This controls the interference in total energy and, separately, transfer across a boundary on the probe side.

### Why the limiting constant cannot be improved

Use compact smooth profiles with positive transverse gap in scaled coordinates. As δ tends to zero, the time delta fixes q_D = q_S with factor 1/2, q_R = q_H, and t/δ² tends to |X_S−X_D|². The exact numerator calculation and smoothness give a limiting kernel −4πi/|X_S−X_D|² with the two longitudinal matches and the transverse conservation delta. All polarizations are included by taking the S,D inner product and leaving the H polarization unchanged. A direct triangular integration for the boxes above gives modulus about 0.156011.

For the supremum use matching longitudinal profiles. In the normal direction take normalized x⁻¹ᐟ² on [1,M] and its reflection. In logarithmic coordinates the kernel becomes convolution by 1/[2 cosh(x/2)], of mass π. Long intervals approach that norm. First use matching tangential profiles constant over an interval much longer than M, approaching the tangential convolution mass for each fixed M. Smooth the edges. Dilate both profiles together into an arbitrarily small neighborhood of the dividing line. The form is scale invariant. The H spectrum and its matching test can now be fixed smooth functions whose overlap tends to one under the tiny shifts. Finally let δ tend to zero for each fixed positive gap. This proves sharpness without assuming uniform convergence as the gap closes. It need not isolate the scattered wave from a bright original H.

## The physical interpretation of the forward term

With unitary transverse Fourier transforms the kernel acts by multiplication on the H envelope,

    −16π³ i [ (−Δ)⁻¹ ∫ S(X,q) conjugate(D(X,q)) dq ] H(X,q_H),

where X here denotes transverse position. The factor (2π)² converts the product of three transverse fields. Adding the conjugate beat makes the phase real before multiplication by −i. The isolated positive transfer is one sideband of that modulation.

There is an independent normalization check. In units of a reference length use u = T+z, v = T−z. For a rapidly oscillating strain with unit plus/cross norm, unitary three-dimensional envelope Ψ and its real conjugate, the positive half is δ³ᐟ²(2π)³ᐟ² Ψ exp(iu) times its TT tensor. The leading averaged quadratic stress gives 8πG T_uu/c⁴ = δ³(2π)³ |Ψ|² in these units. Solving −ΔH/2 = 8πG T_uu/c⁴ and integrating along u gives precisely the coefficient 16π³. This matching of a mixed term is not a derivation of the full finite-amplitude vacuum evolution. The positive total density also has a zero-frequency part. In the [parallel null-dust model](PhaseReadout.md) the potential has a logarithmic exterior and only relative phases are used.
