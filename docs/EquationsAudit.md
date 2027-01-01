# Does the update solve the intended vacuum equations?

**The local equation passes.** The [independent calculation](../experiments/localized/check_equations.py) evaluates the Ricci tensor directly after the production solver supplies the ten second time derivatives of the metric. It recovers vacuum Ricci on constrained test data and the expected nonzero Einstein tensor on deliberately defective data. The distinction matters for any proposed amplifier. A solver can satisfy its reduced equations while evolving a state that violates the vacuum constraints.

## From the metric to the field equation

Use signature (−,+,+,+), units G = c = 1 and the future unit normal n. Indices a through d run over spacetime. Define the Levi-Civita connection, its harmonic contraction and the Ricci tensor by

    Γᵃ_bc = ½ gᵃᵈ (∂ᵦ g_dc + ∂c g_db − ∂d g_bc)
    Cₐ = g_ad gᵇᶜ Γᵈ_bc
    R_ab = ∂c Γᶜ_ab − ∂b Γᶜ_ac + Γᶜ_cd Γᵈ_ab − Γᶜ_bd Γᵈ_ac.

The [harmonic equations](Harmonic.md) evolve the metric by setting

    F_ab = R_ab − ½ (∇ₐ C_b + ∇ᵦ Cₐ) = 0.

Here ∇ is the spacetime covariant derivative. Differentiating the connection produces second derivatives of the metric. Subtracting the symmetric gauge derivative cancels all principal terms except −½ gᶜᵈ ∂c ∂d g_ab. The [kernel](../experiments/localized/harmonic.cu) uses this wave operator and explicit quadratic source terms. The audit takes a separate route through the connection formula above, including differentiation of the inverse metric.

For a smooth solution, the contracted Bianchi identity applied to the trace reversal of F gives a homogeneous wave equation for C with curvature coupling. Gauge data and their normal derivatives must vanish initially and remain compatible with the boundaries. On the initial slice, the vacuum constraints supply the missing normal derivative conditions when the reduced equation holds and C vanishes there. An initial gauge check alone cannot establish this. See [Lindblom et al., equations 3–12](https://arxiv.org/abs/gr-qc/0512093).

## What the executable test does

A metric's value, first derivatives and second derivatives at one point form its second-order jet. Prescribe the spatial dependence of the metric as a quadratic polynomial and that of its time derivative as an affine function. This realizes arbitrary values of the jet except the second time derivatives. The centered spatial stencils differentiate those polynomials exactly in real arithmetic.

A temporary C++ bridge calls the production right-hand side at the center of a 5 × 5 × 5 box. This is a single stencil evaluation, with no integration step or boundary rule. The returned accelerations complete the jet. In Python, compute the full connection and differentiate it along each coordinate using complex steps. For example, to obtain ∂k Γ, evaluate Γ at the metric and derivative arrays displaced by iδ times their respective k derivatives. Divide its imaginary part by δ = 10⁻²⁴. Matrix inversion is analytic locally for the nonsingular jets used here. This calculation never evaluates the kernel's expanded quadratic source.

The first family consists of 64 generic Lorentzian metrics with nonzero shift, positive spatial metric, mixed derivatives and no imposed gauge or Einstein constraints. The largest absolute component of F was 1.05 × 10⁻¹⁴. The largest absolute Ricci component was 1.805. The distinction between these numbers is the reason for testing the initial constraints separately.

## Why the compact seed works

Inside the unit ball let f(x) = (1 − x·x)¹⁰/720 and continue it by zero outside. For a constant unit axis e, set A = e × ∇ and B = e Δ − ∇(e·∇) using Euclidean derivatives. Apply the operator AᵢBⱼ + AⱼBᵢ to f. In Fourier variables A is perpendicular to both the wave vector and the plane containing that vector and e. B lies in that plane and is transverse. Their symmetric product therefore has zero trace and divergence. This also follows from the commuting derivatives directly. The vanishing power at the edge prevents a surface distribution in these derivatives.

For L = 1 − x·x the third derivatives inside satisfy

    ∂i ∂j ∂k f = ½ L⁸ (xᵢ δⱼₖ + xⱼ δᵢₖ + xₖ δᵢⱼ) − 8 L⁷ xᵢ xⱼ xₖ.

The test contracts this tensor with A and B independently of the [explicit seed](../experiments/localized/constraints.py). It checks agreement, trace and divergence at 64 interior points with oblique axes. The momentum check uses derivatives of the potential construction.

## Constrained and defective cases

Write γ for the spatial metric, D for its connection, and K for extrinsic curvature with Kᵢⱼ = −½ ∂ₜ γᵢⱼ at unit lapse and zero shift on the initial slice. For γᵢⱼ = ψ⁴ δᵢⱼ and Kᵢⱼ = ψ⁻² Pᵢⱼ with trace-free P, the [conformal constraints](Constraints.md) reduce to

    H = 2 G_nn = ³R + (tr K)² − Kᵢⱼ Kⁱʲ = −8 ψ⁻⁵ Δψ − ψ⁻¹² |P|²
    Mᵢ = −G_ni = Dⱼ Kʲᵢ − Dᵢ tr K = ψ⁻⁶ ∂ⱼ Pⱼᵢ.

The Euclidean trace of the Hessian of ψ is fixed by Δψ = −|P|² ψ⁻⁷/8. Its trace-free part, gradient and positive value can be chosen locally. Set ∂ₜ g₀₀ = 0 and ∂ₜ g₀ᵢ = −2 ∂ᵢ log ψ so the initial harmonic constraints vanish. The 64 constrained jets gave a largest absolute component below 3.4 × 10⁻¹⁵ across C, Ricci and F. These jets test local identities without assuming a global solution for each random choice.

As a negative control increase Δψ by 1/8 and ∂ₓ Pₓᵧ by 1/2, preserving symmetry and zero trace. The predicted defects are H = −ψ⁻⁵ and Mᵧ = ψ⁻⁶/2. With unit lapse and zero shift the direct curvature calculation gives H = R₀₀ + γⁱʲ Rᵢⱼ and Mᵢ = −R₀ᵢ. All 64 defective jets reproduced these signs and magnitudes within 10⁻¹¹ even though C and F passed the same tolerance.

## A launch check

At 12 cells per unit and pump strength 2,500 the [loaded launch](../experiments/localized/loaded.py) is checked for all four sign pairs. Recover P from the time derivatives of the physical metric. Each data seed flips with its own bit, the pump stays fixed and the conformal source is common. We also check the initial metric, gauge velocities and mass normalization. Direct point summation of the Newton kernel at three exterior cells agreed with the padded FFT evaluation to within 5 × 10⁻¹⁶. This compares two evaluations of the same discretized source and avoids its singular diagonal. It supplies no continuum error estimate.

## Reproduce

From a checkout with NumPy, SciPy and a C++17 compiler named `g++`, run

~~~bash
OPENBLAS_NUM_THREADS=1 python3 experiments/localized/check_equations.py
~~~

The printed maxima can vary slightly across numerical libraries. The executable bounds are looser than the displayed errors to accommodate floating-point variation. This audit checks local equations, sign conventions and the initial load. The [Kasner check](../experiments/localized/kasner.py) tests a time step on an exact solution. [Adaptive evolution and causal tracking](Adaptive.md) require additional grid, boundary and gauge controls. Neither local test can establish regular dispersal, a horizon or a reusable gate.

## Do the vacuum constraints hold on evolved slices?

The [spatial audit](../experiments/localized/adm_residual.py) tests saved snapshots directly. The input is a cubic array of twenty symmetric metric and velocity fields in [harmonic solver order](Harmonic.md). It uses the three-dimensional connection of γ, independently of the spacetime wave operator. For shift covector βᵢ = g₀ᵢ and positive lapse α = √(γⁱʲ βᵢ βⱼ − g₀₀), evaluate

    Kᵢⱼ = (Dᵢ βⱼ + Dⱼ βᵢ − ∂ₜ γᵢⱼ)/(2α)
    H = ³R + (tr K)² − Kᵢⱼ Kⁱʲ
    Mᵢ = γʲᵏ (Dⱼ Kₖᵢ − Dᵢ Kⱼₖ).

Compute ³R by contracting the direct Ricci formula above over three spatial indices. Use centered fourth-order first differences once on γ and β and again on the spatial connection and K. This requires four cells of extra data around the measured ball. The composed derivatives need not resolve steep gradients on coarse grids.

For a centered even cube, the function `residuals(u,h,radius=.375)` uses only cell centers strictly inside the coordinate ball for its reported averages. Weight each by √det γ times the common coordinate volume. All local spatial tensor norms below raise indices using γ⁻¹. Here ⟨·⟩ means the normalized weighted mean.

| Output | Definition |
|---|---|
| `cells` | Number of included cell centers |
| `H_rms`, `M_rms` | √⟨H²⟩ and √⟨γⁱʲ Mᵢ Mⱼ⟩ |
| `H_scale` | √⟨‖Ric(γ)‖² + (tr K)⁴ + ‖K‖⁴⟩ |
| `M_scale` | √⟨‖D K‖²⟩ |
| `H_relative`, `M_relative` | Residual RMS divided by its corresponding scale, assigned zero on a vanishing scale |

The scales express local geometric variation. Ratios can be poorly conditioned when the fields are almost flat. Report the absolute residuals and scales alongside them. These diagnostics measure violations in the supplied spacetime slicing. They are distinct from the initial conformal Poisson residual and the harmonic gauge error. No individual residual bounds the error in a tiny mixed response.

### Analytic controls for the spatial audit

Run `python3 experiments/localized/adm_residual.py` to test flat space, a nonzero shift and lapse producing K = γ/2 on a flat slice, a linear Kᵧᵧ = x in flat space, and a curved example.

For the curved test take γ = diag(1, exp(2ax), 1), lapse one, constant shift βˣ = b and Kᵧᵧ = x exp(2ax) with other entries zero. Set ∂ₜ γᵧᵧ = 2(ab − x) exp(2ax) to implement the chosen K. The xy plane has Gaussian curvature −a² and the z factor is flat. Since K has rank one, the two extrinsic terms in H cancel. The connection gives H = −2a² and M = (−1 − ax, 0, 0). With a = 0.7 and b = 0.3 compare the numerical RMS values against the analytic fields averaged at the same cells with weights exp(ax).

| Cells per unit | Absolute RMS discrepancy for H | Absolute RMS discrepancy for M |
|---:|---:|---:|
| 8 | 6.15 × 10⁻⁵ | 1.61 × 10⁻⁴ |
| 16 | 3.83 × 10⁻⁶ | 1.01 × 10⁻⁵ |
| 32 | 2.39 × 10⁻⁷ | 6.28 × 10⁻⁷ |

Halving the spacing reduces both errors by about sixteen on this smooth test. Evolution data must be checked for convergence separately.
