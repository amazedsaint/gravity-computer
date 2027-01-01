# A reflection obstruction for opposite pump phases

**With opposite pump signs, a change below 0.29% in each input polarization reaches an exact obstruction to robust restoration.** The result applies to the [displaced launch](Delayed.md) with reflection-equivariant evolution and registration. It allows arbitrary nonlinear vacuum dynamics. The tolerance here concerns changes of tensor shape. A promise limited to rescaling a fixed polarization does not include these changes.

A [polynomial check](PairVerdict.md) verifies the tensor identities and gives an obstruction even when the perturbations preserve both incident free norms. Uniqueness and equivariance are assumptions for the regular development being measured.

[Direct checks](../experiments/localized/check_reflection.py) · [Seed definition](Constraints.md) · [Launch code](../experiments/localized/delayed.py) · [Receiver target](../experiments/localized/analyze_delay.py)

## What reflection changes

Use the compact tensor Tₑ for a unit axis e. Write

    D = (Tₓ − Tᵧ)/√3
    R = (T_{(y−z)/√2} − T_{(y+z)/√2})/√3
    Z = T_z.

For an orthogonal map U, transform both the argument and tensor indices by (U·T)(x) = U T(Uᵀx) Uᵀ. The seed formula contains one cross product and is even in the polarization axis. Consequently U·Tₑ = det(U) T_{Ue}. Under the reflection S(x,y,z) = (x,y,−z), D and Z are odd while R is even. The two data centers on the x axis and each of the two receiving centers on the y axis are fixed. The two D pumps on the z axis are exchanged and negated. Translation to either receiving center and isotropic rescaling preserve these parities.

The three tensor shapes are orthogonal with equal norm in the continuum Euclidean L² inner product over a unit ball. Reflection in z separates R from D and Z. Interchanging x and y separates D from Z. The pointwise sum Tₓ + Tᵧ + T_z is zero, as is seen by summing the explicit seed formula using the identity matrix for the sum of the three axis projectors. Rotational invariance gives the same norm for every Tₑ and inner product −‖Tₑ‖²/2 for any perpendicular pair. This proves the normalization. The executable checks the actual sampled norms independently.

## A nearby pair of inputs

Let θ = 0.00285, C = cos θ, s = sin θ, ε = 0.01 and k = ε(−0.00019665). Suppress the common amplitude ε and the fixed translations. The two input tensors and their projections onto opposite parity spaces are

    L = C D + s R + k Z          L₀ = C D + k Z
    B = −s D + C R + k Z         B₀ = C R.

These perturbations remain compact and transverse trace-free. Their relative distances, measured separately in the original seed norms, are

    δL = ‖L − L₀‖/‖L‖ = |s|/√(1+k²)
    δB = ‖B − B₀‖/‖B‖ = √(s²+k²)/√(1+k²)
    Δ = max(δL, δB) = 0.00284999682025…

These are changes to the free conformal data. Re-solve the vacuum constraints for each geometry. No bound on the change in the evolved field is assumed.

For signs a,b on the data and c,d on the pumps, S maps the changed launch to

    (a,b,c,d)  ↦  (−a,b,−d,−c).

The supports are disjoint. Thus the scalar source for the conformal factor is independent of the signs and invariant under S. Uniqueness of the positive conformal solution with ψ → 1 at infinity gives the reflected metric. The extrinsic curvature K = ψ⁻² P has the sign transformation above. The [harmonic initial velocities](Harmonic.md) transform consistently. Geometric uniqueness of a regular Cauchy development transports this relation to the spacetime [under that isometry](https://arxiv.org/abs/1309.7591). Any boundaries, pump supplies, frame choices, measurement rules and further processing used in the argument must also respect the reflection. An oriented external reference can break the symmetry.

## Why a nonlinear receiver still faces a conflict

Fix c = −d. The pump setting is unchanged by reflection. The [delayed receiver](../experiments/localized/analyze_delay.py) uses a translated half-width copy of the nominal **left input L**. Write W for this template normalized to unit norm, and F for the output in units of the desired norm. Its odd fraction in the continuum is

    α = ‖W − S·W‖/2 = √((C²+k²)/(1+k²)) ≈ 0.999995938752749.

Indeed the odd part is proportional to C D + k Z and the even part to s R. On the actual half-width sampled balls the odd fractions are 0.99999597887, 0.99999593870 and 0.99999593875 at 8, 12 and 16 cells per unit.

Let the desired output be YW with Y = (−1 − a − b + ab)/2. When b = +1, both choices of a require −W. At the changed launch reflection equivariance makes the two realized outputs X and S·X. Their errors are ‖X + W‖ and ‖X + S·W‖. The triangle inequality gives

    max(‖X + W‖, ‖X + S·W‖) ≥ ‖W − S·W‖/2 = α.

This two-row geometric bound is sharp for unconstrained X at X = −(W + S·W)/2. Holding the nominal target fixed therefore forces relative error of at least 0.99999593 on one of these words. If the child is instead matched to the perturbed input L₀, its template is exactly odd and the bound becomes 1. A separate pure Z target is also exactly odd.

This holds even for an arbitrarily strong nonlinear response. No common offset or phase convention consistent with the reflection removes the conflict. If a decoder instead emits a **reflection-invariant label**, take b = −1. Now the two reflected words require opposite labels while invariance forces equal labels. Such a decoder also fails. An asymmetric decoder acting on distinguishable tensor fields is outside both claims.

There is a more general form. Suppose the output action is a fixed isometry J. Starting from a = +1, the target is −W for either b. After the sign flip the two required targets are −W and +W. Both must lie within twice the worst error of J(−W). The triangle inequality gives a worst error of at least 1/2. If J fixes the origin, J(−W) has norm one. In a Hilbert space one of its distances to the two antipodes is at least √2, giving an error of at least 1/√2.

## How much symmetry breaking does the nominal launch need?

The nominal L and B contain small components of the other parity. Let Pₐ denote the nominal signed pair (aL, B) at b = +1, with the opposite pumps fixed. Measure differences by the maximum of the two data-seed distances divided by their respective nominal norms. Then dist(S·Pₐ, P₋ₐ) = 2Δ. This identity holds for the free seeds. Include the new constraint solve inside the map F.

Let e bound the two nominal errors relative to −W. Define σ to bound ‖F(S·Pₐ) − S·F(Pₐ)‖. Allow any nonlinear map, and let G bound its ratio of output distance to input distance on just the comparison pairs (S·Pₐ, P₋ₐ). The triangle inequality along

    −S·W → S·F(Pₐ) → F(S·Pₐ) → F(P₋ₐ) → −W

gives **2α ≤ 2e + σ + 2GΔ**. Hence with σ = 0 and e ≤ 0.064, the nominal child requires G ≥ (α − 0.064)/Δ ≈ **328.42**. This is sensitivity to off-nominal polarization changes. It is distinct from gain on the two-bit mixed component. For a specified G the required symmetry defect is at least max(0, 2α − 2e − 2GΔ). The estimate alone does not rule out successful operation at exactly the nominal inputs.

## Equal pump phases

A rigid Euclidean symmetry preserving the two data balls and the two pump balls as sets fixes their common midpoint and maps the x and z axes to themselves up to signs. It is diagonal in the given axes. The different ball radii distinguish the data from the pumps. With c = d and the pump signs fixed, preserving the D pumps requires determinant +1.

A proper map fixing each data center is the identity or (x,y,z) ↦ (x,−y,−z). Both preserve D, R and Z, so neither flips a nominal data sign. An input that becomes odd under such a map is at least a full nominal norm away from the even input. A proper map exchanging the centers preserves D and Z and negates R. Its transformed L has normalized inner product (−2Cs + k²)/(1+k²) with B. To enable a swap with either sign by perturbing **both** inputs within relative radius r, the triangle inequality requires

    r ≥ ½ √(2 − 2 |−2Cs + k²|/(1+k²)) ≈ 0.70509.

Thus this rigid symmetry argument gives no sign-flip obstruction for nearby inputs at a single fixed equal-phase setting. If the same device must work under *both* equal-phase settings without changing its decoder, S exchanges those settings and the original reflection conflict applies across them. This is an additional robustness requirement.

## Reproduce

~~~bash
OPENBLAS_NUM_THREADS=1 python3 experiments/localized/check_reflection.py
~~~

The test evaluates both spatial tensor indices under each reflection, the actual half-width child template and its odd fraction, the sampled distances and the equal-phase exchange bound on 8, 12, 16 and 24 cells per unit. At 8 cells per unit with pump strength 3 and displacement 1.25 it solves the conformal problem for the changed shapes and tests the transformations of all twenty initial metric and velocity components for all sixteen words. The inequalities above concern the stated registration assumptions and exact symmetries. Numerical evolution and a physical receiver require separate verification.
