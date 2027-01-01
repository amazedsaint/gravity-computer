# Which phase does the optical NAND gate restore?

**The three-stage switch suppresses small data-phase errors when the harmonic supplies are fixed. It passes a shared phase shift through to both children.** Consequently the choice of reference frame matters. A lab can test the distinction by rotating a data signal, then a pump, then all sources together, and measuring the complex field in a fixed frame.

[Exact design](ExactSwitch.md) · [Finite error proof](IndependentBounds.md) · [Control experiment](../experiments/parametric/phase_control.py) · [Recorded checks](../results/phase_control.txt)

## Why this test follows from the vacuum manuscripts

OpenAI's [*Vacuum gravitational collapse V*, lines 20400–20409](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L20400-L20409) identifies two obstacles for a fixed point h. For a homogeneous return of degree ℓ greater than one, differentiating along h gives ℓh. A return with R(exp(iδ)h) = exp(iδ)R(h) satisfies DR(h)[ih] = ih at a nonzero fixed point. The latter direction cannot contract. The manuscript's cubic row has precisely this phase symmetry because the product contains two incident amplitudes and one conjugate [at lines 846–859](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L846-L859).

The manuscript [combines cubic and quartic paths](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L20411-L20428) in a recurrent system that generates a supply internally. Its [illustrative scalar sum](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L865-L895) uses phase exponents 1, 2 and 0 and matches the time and variation of the measurements. These different exponents allow cancellation at the chosen state. Our [material-wave model](ParametricSources.md) uses independently prepared harmonic supplies and a fundamental reference. It has a different symmetry acting on the entire set of fields. The optical calculation below tests that symmetry and makes no claim about the full vacuum evolution.

## Full-field rotation

In each section the fundamental s and harmonic b evolve in normalized distance z according to

    s′ = conjugate(s) b       b′ = −s².

For c = exp(iδ), the pair (cs, c²b) satisfies the same equations. Indeed conjugate(c)c² = c. By uniqueness this transformation commutes with propagation. The input combiner, interstage routing and final splitter act linearly among modes of the same frequency. Therefore rotating both data inputs and the fundamental reference by δ, and all incident harmonic fields by 2δ, rotates every emitted fundamental by δ and every emitted harmonic by 2δ. This identity holds for arbitrary complex inputs and section lengths in the model.

Encode bit 0 by +1 and bit 1 by −1. For clean data, a child with nominal signed NAND target σ in {+1,−1} becomes σ exp(iδ). Its error against the original fixed target is exactly

    |σ exp(iδ) − σ| = 2 |sin(δ/2)|.

Modulo full turns, the largest allowed absolute angle at tolerance 0.064 is 2 asin(0.032) ≈ 0.06401093 radian, or 3.66756 degrees. Against a target that shares the rotation the error is zero. Even a perfect device would need a physical way to maintain or measure a shared reference. A constant shift of the whole circuit and independent phase drift between gates are different experiments.

## Which pump carries the phase?

Write δ₂ and δ₃ for **half** the actual phase shifts of the two nonzero harmonic supplies. For one section let p be the derivative of the outgoing signal phase with respect to the incident signal phase at fixed harmonic. Let g be the derivative with respect to half the incident harmonic phase at fixed signal. Differentiating the joint rotation gives

    p + g = 1.

These are derivatives around a real trajectory with a nonzero signal. Take a as the magnitude of its incident signal, B as its real incident harmonic, E² = a²+B² and S,b as its real signal and harmonic along the trajectory. Give the incident signal the infinitesimal phase shift ε. The conserved quantity Im(s² conjugate(b)) changes to first order by 2a²Bε. The phase derivative along z is minus this quantity divided by |s|². This gives

    p = 1 − 2a²B ∫₀ᵗ S(z)⁻² dz
      = a² [1 − Bt + B b(t)/S(t)²] / E²,

using (b/S²)′ = 1 − 2E²/S². The calculation also applies to a negative nominal signal using its phase relative to the signed target.

The [equalizing section](ExactSwitch.md) supplies magnitude A = √2/3. For the middle section, B₂ = λA and t₂ = 2 asinh(λ)/(A√(1+λ²)). The outgoing harmonic is −B₂ and the signal magnitude remains A. The design equation

    1 − λ² − 2λ asinh(λ)/√(1+λ²) = 0

gives p₂ = 0 and hence g = 1 in this section. Any infinitesimal phase from the combiner and first section drops out. The phase entering the last section varies by δ₂.

The last section uses B₃ = 4/3, t₃ = acosh(3)/√2 and has residual harmonic zero. Since A²/(A²+B₃²) = 1/9 here, p₃ = (1−B₃t₃)/9. The balanced splitter leaves the phase unchanged. The phase of either child therefore varies to first order by

    g₂ δ₂ + g₃ δ₃
    g₂ = p₃ ≈ −0.073548219301
    g₃ = 1 − p₃ ≈ 1.073548219301

For derivatives per radian of the physical harmonic phases divide these numbers by two. In a frame rotating by δ₃, the first-order residual is g₂(δ₂−δ₃). With both pumps shifted together but the fundamentals held fixed, the slope is one. Exact finite rotation of the nominal output follows when the fundamentals also move with the pumps.

## A finite phase budget with simultaneous local errors

Suppose the [certified input, supply and junction bounds](IndependentBounds.md) hold in a common frame rotated from the measurement frame by δ. The three-stage theorem places each child in the form σ exp(iδ)(1+r+iy) with |r| < 0.019 and |y| < 0.003. Its squared error from σ in the fixed frame is

    (1 − cos δ + r)² + (sin δ + y)².

Let d be the absolute angle wrapped into [0,π]. For d ≤ 0.0575 the expression is at most (0.019+d²/2)² + (0.003+d)² < 0.064². For 0.0672 ≤ d ≤ π/2 the imaginary part after rotating the difference back has magnitude at least sin(0.0672)−0.003, greater than 0.064 by sin(x) ≥ x−x³/6. For π/2 ≤ d ≤ π the real part has magnitude at least 1−0.019. Thus every allowed field passes through 0.0575 radian, and every one fails from 0.0672 radian to π. These sufficient statements leave a gap for individual fields. The control script checks the endpoint inequalities using rational arithmetic.

## Independent checks

The experiment compares the SDK using 512 Runge–Kutta steps per section with an independent SciPy DOP853 integration of all four real field coordinates. The independent implementation solves the calibration equation in the variable asinh(λ). It compares the two outputs, two unused input modes, three residual harmonic modes and three empty tap modes. Across 76 comparisons the largest difference was below 2.1 × 10⁻¹². The 48 joint rotation checks include biased, non-real incident fields.

To check the slopes, a separate integration advances the imaginary variations Y,Q along the real signal S and harmonic b via Y′ = S Q − b Y and Q′ = −2 S Y. All five phase derivatives agree with the formula within 6 × 10⁻¹⁵. A centered fourth-order finite difference of the SDK complex output agrees within 1.1 × 10⁻¹².

| Incident rotations at δ = 0.08 radian | Worst error against the fixed target |
|---|---:|
| Both data at δ | 0.00008766 |
| Both data and reference at δ | 0.00002121 |
| Only section 2 pump at 2δ | 0.00582526 |
| Only section 3 pump at 2δ | 0.08579967 |
| Both harmonic supplies at 2δ | 0.07999086 |
| Harmonic supplies at −2δ and +2δ | 0.09129375 |
| All fundamentals at δ and harmonics at 2δ | 0.07997867 |

The separate supply shifts deliberately exceed the small local imaginary error budget. The table tests sensitivity beyond that guarantee. In a two-generation experiment the same global rotation is applied to each fresh field, with the parent's already rotated children fed directly into the next gates. In all 16 forks every second-generation output missed its fixed-frame target by more than 0.064 and met its shared-frame target within 2 × 10⁻¹³. No gain or phase was fitted to measured outputs.

~~~bash
OPENBLAS_NUM_THREADS=1 python3 experiments/parametric/phase_control.py
~~~
