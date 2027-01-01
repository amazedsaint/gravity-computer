# Searching for a marginally outer trapped surface

A coordinate sphere can miss a distorted surface. The [local finder](../experiments/localized/mots.py) solves for the angular shape of a closed surface with zero future outgoing expansion. It checks the ingoing expansion, samples nearby surfaces, and reports failures as unresolved. It uses its own interpolation, extrinsic curvature reconstruction and surface geometry, independently of the [fixed-sphere diagnostic](Pilot.md).

**Interpretation.** A numerical candidate is evidence for excluding that launch from a regular dispersal experiment. It cannot establish that the surface is outermost, identify an event horizon or bracket the onset of collapse. An unsuccessful local search supplies no dispersal endpoint.

## Use on a saved state

Run the analytic controls from the repository root.

~~~bash
OPENBLAS_NUM_THREADS=1 python3 experiments/localized/check_mots.py
~~~

For an in-memory harmonic state, use the following call. The array contains 10 metric deviations from Minkowski space followed by their 10 coordinate-time derivatives in symmetric upper-triangle order. Spatial axes are uniform cell centers with the origin at the box center. A centered crop is sufficient if it includes each surface plus the interpolation stencil. For example, a half-width of 0.875 accommodates a radius of 0.55 at 16 cells per unit.

~~~python
from experiments.localized.mots import search

report = search(u, h=1/n, seed=0.45, degree=8, tolerance=0.01, offset=0.04)
~~~

The seed is a coordinate radius. Repeat with different radii, spectral degrees, spatial grids, times and numerical controls. The residual tolerance has units of inverse length and uses the project's unit launch radius. It is an empirical screen. Report the actual residuals and signs alongside the status.

| Field | Meaning |
| --- | --- |
| `projected`, `converged` | Euclidean norm of the retained outgoing harmonics and whether it reached 10⁻⁸. |
| `out_max` | Maximum **absolute** outgoing expansion on a separate validation mesh. |
| `in_min`, `in_max`, `ingoing_negative` | Signed ingoing extrema and whether every validation sample was negative. |
| `r_min`, `r_max`, `area` | Sampled coordinate radius extrema and the physical area from the induced metric. |
| `status` | `candidate` requires projected convergence, `out_max ≤ tolerance` and `in_max < −out_max`. Otherwise the result is `unresolved` with a reason. Early failures omit unavailable values. |
| `inner_out_max`, `inner_in_max`, `inner_trapped` | At 0.96 times the fitted radius by default, both **signed** maxima must be negative for the flag to be true. |
| `outer_out_min`, `outer_in_max`, `outer_positive` | At 1.04 times the fitted radius by default, the flag tests whether the outgoing minimum is positive. |

The two offset checks use radial rescaling about the chosen origin. They supply separate sign evidence and leave the fitted-surface status unchanged. An offset evaluation failure gives `offset_reason`. Sign samples can miss narrow angular features and share interpolation errors with the fit. Require margins relative to observed errors under independent refinement.

## Geometry and solution

Represent the surface by X = R n, where n is the Euclidean unit radial vector. Expand R in all real spherical harmonics through degree L. Every direction must admit one positive radius. Displaced, distorted and reflection-asymmetric shapes are allowed. Separate components or a surface excluding the origin can escape detection. For background see [Thornburg's star-shaped horizon finder](https://arxiv.org/abs/gr-qc/0306056). The implementation here uses a spherical harmonic projection.

Tensor-product quintic Hermite interpolation on six grid points per axis matches values and fourth-order centered first and second derivatives at each cell endpoint. Differentiate the same polynomial to obtain spatial derivatives. Recover the spatial metric γ, covariant shift β, lapse α and extrinsic curvature K from the interpolated metric and its derivatives.

    α² = βᵢ γⁱʲ βⱼ − g₀₀
    Kᵢⱼ = (Dᵢβⱼ + Dⱼβᵢ − ∂ₜγᵢⱼ) / (2α)

Here D is the spatial Levi-Civita connection. In an orthonormal frame on the unit sphere, form tangents X_A and induced metric q_AB = γ(X_A, X_B). The outward normal covector s is proportional to n − ∇ₛR/R, normalized with γ⁻¹. With the Hessian taken on the unit sphere and Γ the spatial Christoffel symbols, the future expansions are

    H = −qᴬᴮ sᵢ (Hess_AB Xⁱ + Γⁱⱼₖ X_Aʲ X_Bᵏ)
    θ± = ±H − qᴬᴮ Kᵢⱼ X_Aⁱ X_Bʲ.

Use Gauss–Legendre quadrature in cos θ with L+5 rings and twice that many plus one equally spaced azimuths per ring. Damped Newton steps drive the first (L+1)² projections of θ₊ to zero. The Jacobian differentiates the pointwise expansion with respect to the radius, two angular derivatives and three angular Hessian entries, then applies the harmonic basis by the chain rule. Independent validation uses 2L+7 rings and an azimuth shift of 0.371 of a cell. At L = 8 this fits 81 coefficients on 351 samples and checks 1,081 other directions.

## Analytic controls

The [checks](../experiments/localized/check_mots.py) exercise flat space, a failed out-of-domain search, a nonfinite state, a prescribed time derivative, and two forms of Schwarzschild data. In flat space the algorithm finds no finite root. The manufactured spatially constant K = γ/0.45 tests the time derivative sign. It has a spherical root of radius 0.45 with translational freedom. The time-symmetric isotropic Schwarzschild throat has both expansions zero, so it lacks a strict negative ingoing margin.

For ingoing Kerr–Schild Schwarzschild data, let R = 2M = 0.45. Use g = η + (R/r) k ⊗ k with k = (1, x/r). The exact horizon has area 4πR² and ingoing expansion −2√2/R for the chosen normalization. Displace the center by (0.06, −0.02, 0.03). The exact radial extrema become 0.38 and 0.52. At degree 8 the controls give the following results.

| Cells per unit | Max absolute θ₊ on validation mesh | Absolute area error | Status |
| ---: | ---: | ---: | --- |
| 16 | 0.01219 | 0.000646 | Unresolved |
| 24 | 0.002145 | 0.000174 | Candidate |
| 32 | 0.000729 | 0.000041 | Candidate |

The coarsest fit reaches the projected tolerance yet fails the independent angular test. All three grids find negative inner expansions and positive outer outgoing expansion at the sampled offsets. As a second shape test, a spatial coordinate stretch by (1.12, 0.93, 1.03) makes the centered horizon an ellipsoid in grid coordinates. At 24 cells per unit, increasing degree from 6 to 8 reduces the validation residual from 0.01142 to 0.00297. These controls test the finder on supplied data. They leave verification of the evolution and its constraint errors separate.
