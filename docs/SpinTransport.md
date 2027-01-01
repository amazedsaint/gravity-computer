# What a detector sees after gravitational focusing

**The same focusing gain can hide different polarization errors.** Two smooth gravitational pulses shift four waves from one incoming frequency to two different frequencies at a chosen crossing. In the model below the two possible pulse settings give identical area compression and the same amplitude factor of 1.12468. A stationary observer measuring relative accelerations at the crossing can distinguish the settings. The difference comes from how rapidly the focused wavefront continues to change there.

This is a linear gravitational perturbation of an exact vacuum plane wave. The plane wave extends indefinitely across the transverse directions. The calculation establishes neither a finite energy source nor restoration of a logic signal.

[Metric calculation](../experiments/transport/spin.py) · [Numerical results](../results/spin.txt) · [Four-wave interaction](Resonance.md)

## The two measurements

* A **null screen** uses the same null vector and two transverse axes throughout the experiment. Its curvature component measures the focused mode exactly, including at finite carrier frequency.
* A **stationary observer** uses a clock and two spatial axes perpendicular to the local wave direction. The trace-free part of the tidal tensor on these axes has an additional phase and a small change of polarization. It is a pointwise curvature observable. Recovering strain over a time window would require a detector model.

For a 16-cycle pulse with a reference frequency of 1,024 cycles per unit time, the following numbers describe the instant when the carriers meet. X and Y refer to the incoming transverse axes. The last column measures the change of the complex ratio between the two circular polarizations. Both signs on each axis give the same result.

| Smooth controls | Axis | Extra phase in radians | Polarization error |
|---|---|---:|---:|
| 0 | X | +0.00001734 | 2.51 × 10⁻¹¹ |
| 0 | Y | −0.00004438 | 1.03 × 10⁻¹¹ |
| 1 | X | −0.00014979 | 1.88 × 10⁻⁹ |
| 1 | Y | +0.00038346 | 7.69 × 10⁻¹⁰ |

The errors are tiny here. They depend on the carrier. For an unwindowed mode with reference **angular** frequency 1, the X error grows to 0.00104 on setting 0 and 0.0584 on setting 1. The gain on the null screen alone cannot certify a required polarization tolerance.

## The background and launch

Use dimensionless coordinates u = (t − z)/√2 and v = (t + z)/√2. The background is

    ds² = −2 du dv + dx² + dy² + h(u)(x² − y²) du².

The only independent transverse curvature components are Rᵤₓᵤₓ = −h and Rᵤᵧᵤᵧ = h. Their sum vanishes, so the vacuum equations hold. Two pulses of width w = 1/4 have centers 0 and 1 and signed areas a and b. Inside a pulse of area c and center u₀, set

    h(u) = 128 c cos⁸(π(u−u₀)/w) / (35 w).

Set h to zero elsewhere. This profile has seven continuous derivatives. A rectangular check uses c/w inside each pulse. The table gives rounded controls. The program lists the full numerical values.

| Profile | a | b |
|---|---:|---:|
| Smooth 0 | −0.271131157227 | +0.336876531235 |
| Smooth 1 | +0.169891829661 | −0.545729392726 |
| Rectangular 0 | −0.279837136493 | +0.354419290640 |

Start at u = −1/4 with Aᵢ = 1 and Aᵢ′ = 0. Primes mean differentiation in u. Integrate

    Aₓ″ = h Aₓ       Aᵧ″ = −h Aᵧ       Iᵢ′ = 1/Aᵢ²       Iᵢ(−1/4) = 0.

Stop at u = 2. Work only where both Aᵢ stay positive. For rectangular controls use continuous Aᵢ, Aᵢ′ and Iᵢ across each switch. Differential checks are inside the smooth pieces. The target is Aₓ = 1/√2 and Aᵧ = √5/2 at reception.

## An exact linearized gravitational wave

Let p be a constant two-vector, κ a nonzero angular frequency conjugate to v and ε a constant symmetric trace-free two-by-two complex matrix. Define

    σᵢ = Aᵢ′/Aᵢ       qᵢ = pᵢ/Aᵢ       D = 1/√(Aₓ Aᵧ)
    S = v + Σᵢ [qᵢ xᵢ − σᵢ xᵢ²/2 + pᵢ² (Iᵢ(u) − Iᵢ(2))/2]
    sᵢ = ∂ᵢ S = qᵢ − σᵢ xᵢ          f = D exp(i κ S)
    mᵢ = dxᵢ + sᵢ du.

The phase offset makes S vanish at u = 2 and v = x = y = 0. It is set at launch. The [fixed-clock simulation](Conversion.md) translates the origin of v by 2, placing this same event at u = v = 2. The metric is independent of v. In light-cone gauge the metric perturbation is

    ℓ = f [Σᵢⱼ εᵢⱼ mᵢ ⊗ mⱼ + (i/κ) Σᵢ εᵢᵢ σᵢ du ⊗ du].

Use the complex coefficient and its conjugate for a real field. The term proportional to 1/κ is the spin-2 shear correction. This is the plane-wave solution of [Adamo, Casali, Mason and Nekovar, equations (3.2), (3.4) and (3.27)](https://arxiv.org/pdf/1706.08925). Their phase uses the derivative of the inverse transverse frame, which gives −σᵢ in our notation.

### Why this solves the linearized vacuum equations

1. The two identities qᵢ′ = −σᵢ qᵢ and σᵢ′ = (±h) − σᵢ² give 2∂ᵤS = |s|² − h(x² − y²). Thus dS is null. Also □S = −Σᵢ σᵢ, □D = 0 and D′/D = −Σᵢ σᵢ/2. Substitution gives □f = 0 at any κ.
2. The perturbation has zero trace and ℓᵥμ = 0. Its vanishing divergence reduces to ∂ᵥℓᵤμ = Σⱼ ∂ⱼℓⱼμ. For μ = u the derivative of sⱼ contributes −f Σⱼ εⱼⱼ σⱼ. Differentiating the shear correction in v supplies exactly that term. Dropping it generally violates the field equations.
3. In this gauge the linearized Einstein tensor is −(□ℓₐᵦ + 2Rₐ𝑐ᵦ𝑑 ℓᶜᵈ)/2. All components with index v vanish because ∂ᵥ is parallel. In the transverse block the connection terms vanish since they couple to ℓᵥμ, and the curvature term vanishes since ℓᵘᵘ = 0. The remaining scalar wave equations hold by step 1.
4. The linearized contracted Bianchi identity now reduces first to ∂ᵥδGᵤⱼ = 0 and then to ∂ᵥδGᵤᵤ = 0. Every component is proportional to exp(iκv), so these components vanish too.

The covectors mᵢ are parallel along the rays of dS. The tidal component with two v indices is especially simple,

    δRᵥᵢᵥⱼ = −∂ᵥ²ℓᵢⱼ/2 = κ² f εᵢⱼ/2.

Thus the null-screen amplitude ratio at equal phase is D = (8/5)^(1/4) at the target. This is a local amplitude. The transverse area factor Aₓ Aᵧ cancels D². A claim about net energy transfer would require a separate flux calculation.

## The four directions and their frames

At the crossing put d = 1 + |q|²/2. The positive temporal frequency measured by the stationary observer is ω = κd/√2. The spatial covector divided by its temporal component is

    n = (√2 qₓ, √2 qᵧ, 1 − |q|²/2) / d.

The future-directed ray points along −n for the phase convention used here. With Ω the common angular scale, use these positive-frequency modes.

| Pair | p | κ/Ω | Incoming ω/Ω | Outgoing ω/Ω |
|---|---|---:|---:|---:|
| X | (±1, 0) | 1/√2 | 3/4 | 1 |
| Y | (0, ∓√10) | 1/(4√2) | 3/4 | 5/8 |

Conjugating the Y pair gives the four signed covectors of the [local interaction](Resonance.md) at parameter 1/2. Their sum is Ω(3/4, 0, 0, 3/4) in (t,x,y,z) order. These are local phase gradients. The fields have varying wavefronts across any extended interaction region.

Project the transported mᵢ to stationary spatial axes by removing a multiple of dS. The unit screen vectors in (u,v,x,y) order are

    Lᵢ = (qᵢ/d, −qᵢ/d, eᵢ − qᵢ q/d),

where eᵢ is the corresponding transverse unit vector. The X interaction frame is (Lᵧ, −Lₓ), the Y frame is (Lₓ, Lᵧ). A quarter turn multiplies each spin-2 helicity by −1. Thus X acquires a common sign and Y keeps its sign, with no relative helicity phase from these frame choices. Detector corrections still matter.

## Deriving the observer correction

Let T = ∂ₜ and form the symmetric trace-free part of 2δR(T,Lᵢ,T,Lⱼ)/ω² on the two-dimensional screen. This normalization gives the metric amplitude of a monochromatic plane wave in flat space. At our crossing the background is flat, so the linear curvature there is gauge invariant.

For q along either transverse axis set r = |q|² and δ = σ along q minus σ on the other axis. Dividing the measured tensor by f gives

    [ F εₓₓ     G εₓᵧ ]         c = δ² / [κ² d² (r+2)²]
    [ G εₓᵧ    −F εₓₓ ]         F = 1 + 3 i r δ/(2 κ d²) − 3(r²+4)c/4
                                 G = F + 6c.

Here is a direct way to obtain the factors. Freeze the vectors at the observation event. Set U = √2 T and Bᵢ = Lᵢ − qᵢ U/d. Antisymmetry allows replacing Lᵢ by Bᵢ in the tidal tensor. The flat curvature formula gives

    2δR(U,Bᵢ,U,Bⱼ) = ∂ᵤ*∂ᵢ* ℓ(U,Bⱼ) + ∂ᵤ*∂ⱼ* ℓ(U,Bᵢ)
                       − ∂ᵢ*∂ⱼ* ℓ(U,U) − (∂ᵤ*)² ℓ(Bᵢ,Bⱼ),

where the starred derivatives act along U and Bᵢ respectively. With P = Id − q qᵀ/d, the three contractions divided by f are (P ε s)ⱼ, sᵀ ε s + i Σ εᵢᵢ σᵢ/κ and (P ε Pᵀ)ᵢⱼ. Differentiate before setting x = y = 0. In the final flat region use σᵢ′ = −σᵢ² and qᵢ′ = −σᵢ qᵢ. At the event the first derivatives of S along U and Bᵢ are d and −qᵢ. With Σ = diag(σₓ,σᵧ) the second derivatives in the UU, BU and BB blocks are −qᵀΣq, −PΣq and −PΣPᵀ. Taking half the diagonal difference and the off-diagonal entry, then dividing by κ²d²f, gives F and G above. The term in 1/κ is common. The difference between the two responses is quadratic in 1/κ.

For circular tensors h± = (eₓ ± i eᵧ) ⊗ (eₓ ± i eᵧ)/2, launch ε = h+ + ξ h− with ξ ≈ 0.0040658781725455, the elliptic polarization selected by the four-wave interaction. In the transported observer frame the two measured coefficients divided by f are

    H = [(1+ξ)F + (1−ξ)G]/2       J = [(1+ξ)F − (1−ξ)G]/2.

The table reports arg H and |J/H − ξ|. For the compact pulse use exp(iκS) cos⁴(κS/(2N)) on |κS| ≤ πN and zero outside. For integer N ≥ 3 its integral over S vanishes. The shear term uses the negative antiderivative of the pulse from the leading edge in place of (i/κ) exp(iκS), so it also vanishes outside. Inside the pulse the five harmonics have frequency factors 1 + m/N with m from −2 to 2 and weights (1,4,6,4,1)/16. At the center, summing their curvatures and normalizing by the carrier ω² adds 1/N² to both F and G. The reported phase excludes the known frame sign.

At one event the polarization change is invertible when both factors are nonzero. With F and G taken for the chosen pulse, launch the diagonal component divided by F and the off-diagonal component divided by G. Up to a common normalization the required input ratio becomes

    ξ_in = [G(1+ξ) − F(1−ξ)] / [G(1+ξ) + F(1−ξ)].

This would require a different complex correction for each axis. It aligns one observer at the center of the pulse. It gives no guarantee for the rest of the pulse or the nonlinear interaction.

## Independent check

Run from the repository root with NumPy and SciPy installed.

    python experiments/transport/spin.py

The smooth controls were calibrated with 1,024 fourth-order Runge–Kutta steps per pulse. The checker independently integrates Aᵢ, Aᵢ′ and Iᵢ using the adaptive DOP853 method. It builds the metric and its first and second partial derivatives at each point, varies the full Riemann tensor and contracts it with the varied inverse metric. This avoids assuming the reduced field equations or the detector formula in the check.

The 600 off-axis evaluations include both helicity mixtures, four angular scales, five directions and five positions on each of the three backgrounds. Every linearized Ricci component has absolute value below 2 × 10⁻⁹. Removing the shear correction raises the largest residual in one smooth setting to 0.098. A separate comparison at the crossing checks the observer formulas against the metric derivatives, including the sum of all five pulse harmonics. These floating-point checks complement the analytic derivation. They do not test nonlinear backreaction, localized launch or a whole detector time series.
