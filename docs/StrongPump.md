# Screening a strong auxiliary wave before evolution

How far can we turn up the central pump before the initial slice is already unsuitable for a conservative dispersal test? The [solver](../experiments/localized/strong_pump.py) computes the nonlinear Hamiltonian constraint for the isolated R pump. Eleven strengths and five grids give [55 initial data sets](../results/strong_pump.txt). These calculations involve no time evolution.

At p = 30,000 the estimate for an upper bound on the **outward** null expansion is negative on the entire sphere of coordinate radius 1/2. We would exclude this launch from a search for clean dispersal. The inward expansion has the opposite sign there. This sphere is outer trapped, conditional on the numerical sign, and does **not** have two negative future expansions. The test locates neither a critical amplitude for dynamical collapse nor an event horizon.

## Derivation

Use the [compact TT seeds](Constraints.md), maximal initial slice, spatial metric ψ⁴δ and pump P = 2pR(2x). Write dm = |P|² ψ⁻⁷ d³x/(16π), m = ∫dm and ψ(x) = 1 + ∫dm(y)/(2|x−y|). On a sphere of radius r ≥ 1/2, the isolated extrinsic curvature vanishes. The outward expansion is 2Q/(rψ³), with

    Q = ψ + 2r ∂ᵣψ = 1 − (1/2) ∫ (r² − |y|²) |x−y|⁻³ dm(y).

The normal is oriented toward spatial infinity. The angular average of Q is 1 − m/(2r), by the spherical mean of the Newton potential. The density is inversion symmetric by uniqueness. Pair y with −y. Convexity of t ↦ t⁻³ᐟ² gives

    Q ≤ U = 1 − (1/2) ∫ (r² − |y|²) (r² + |y|²)⁻³ᐟ² dm(y).

The sign of the numerator matters. Use this only outside the pump support, including its smooth zero boundary. A negative mean alone does not suffice. A positive U cannot certify safety.

The screen eventually rejects arbitrarily strong pumps at any fixed r > 1/2. For λ ≥ 1 the conformal factor at amplitude λp is at least ψ at p and at most λ¹ᐟ⁴ ψ at p. The upper comparison solves the same elliptic equation as the stronger pump with a larger limit at infinity. The lower comparison is a subsolution. The maximum principle then gives dm(λp) ≥ λ¹ᐟ⁴ dm(p). Thus 1−U grows at least as the fourth root, also at r = 1/2 for a nonzero interior source. This argument needs no collapse scaling law.

## Effect of the two bits

At r = 1/2 the two unit data balls centered at ±1.5 just touch the sphere where the seeds vanish. The extrinsic curvature is still zero there. The balanced launch with ε = 0.01 and independent magnitude errors up to 10% has a combined pointwise tensor norm below 0.1. Indeed, for s = |x|² ≤ 1 the vector d in constraints.tt has norm at most 2 + 8s(1−s)⁷ ≤ 3. Each tensor has norm at most 6. Each normalized polarization difference has norm at most 12/√3. Use |sin(0.00285)| ≤ 0.00285, |cos| ≤ 1 and the small z bias. Only one data ball contributes at each point.

Let ψ₀ describe the pump alone. Adding the disjoint seeds increases ψ by at most the free Newton potential of their unsuppressed squared norm. This follows by comparison since the pump density decreases when ψ increases. The two balls have total volume 8π/3. Centering an equal-volume ball on the evaluation point maximizes the integral of either decreasing radial kernel. For the data contribution to ψ and its gradient, the bounds are respectively 0.01 × 2²ᐟ³/16 < 0.001 and 0.01 × 2¹ᐟ³/8 < 0.002. Hence ψ ≤ 1.001 ψ₀ and the pump density retains at least a fraction 1.001⁻⁷. At this radius 2r = 1. The total obeys

    Q_total ≤ 1 − (1 − U)/1.001⁷ + 0.003.

Only the isolated density needs inversion symmetry. With U about −0.1142 this conservative bound is about −0.1034. This is a written comparison applied to numerical inputs. The table carries no rigorous continuum error bars.

## Reproduce and interpret

~~~bash
python3 experiments/localized/strong_pump.py
python3 experiments/localized/directional.py
python3 experiments/localized/check_strong.py
~~~

The full run uses cell-centered grids with 16, 24, 32, 48 and 64 cells across the pump diameter. The driver reuses the free-space padded FFT kernel. It damps the fixed-point correction by 0.22 for strong sources and 0.8 otherwise. The absolute undamped residual must be at most 2 × 10⁻¹². The relative PDE column uses an independent fourth-order interior Laplacian, normalized by the largest source density. The verification command checks every table row and reruns flat space and three strengths on the coarsest grid.

| p | ADM mass at 64 cells | Mean Q | Upper bound U |
|---:|---:|---:|---:|
| 1 | 0.00015558 | 0.99984 | 0.99988 |
| 3,000 | 0.85632 | 0.14368 | 0.47102 |
| 10,000 | 1.31653 | −0.31653 | 0.20716 |
| 30,000 | 1.88271 | −0.88271 | −0.11420 |

At 10,000 the mean and upper bound straddle zero. The following refinement resolves the sign numerically. At 30,000 the upper estimate varies from −0.11387 to −0.11420, while the independent relative residual falls from 0.0127 to 0.000255. Use the [evolution protocol](Critical.md) to test actual dispersal and amplification. Even much weaker launches may collapse.

## A sharper test at p = 10,000

For an observation direction n, write a = 2ry/(r²+|y|²). Give each source element weight dw = (r²−|y|²) dm / [2(r²+|y|²)³ᐟ²]. Let W = ∫dw = 1−U and let μ be the smallest eigenvalue of the three-by-three matrix ∫aaᵀ dw/W. Pairing each point with its inverse gives

    F(t) = [(1−√t)⁻³ᐟ² + (1+√t)⁻³ᐟ²]/2
    Q(rn) = 1 − ∫ F((n·a)²) dw ≤ 1 − W F(μ) = U₂.

To see the inequality, expand F in powers of √t. Odd powers cancel and the even coefficients are positive, so F is increasing and convex on 0 ≤ t < 1. Apply Jensen's inequality and the minimum eigenvalue bound. The limiting directions at the edge carry zero mass.

On the finest grid μ is about 0.14198. The [refined estimate](../results/directional.txt) U₂ is −0.05116, giving −0.04083 after allowing for the two data balls. All five grids give negative upper estimates. As a check, direct evaluation on the three positive axes gives −0.4747, −0.2298 and −0.2298. Axis samples alone would miss intermediate directions. This is another conservative rejection under the same numerical qualification. It is independent of any assumption about a universal critical exponent.
