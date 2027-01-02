# Does gravity naturally produce the restoration curve?

**Yes as a relative phase in gravitational scattering.** A nonrotating black hole reflects two kinds of gravitational perturbation with exactly the phase difference needed for the function R(f) = 2f/(1+f²). The argument is a scaled frequency. Multiplying the incident strain by two leaves this phase unchanged.

Two tests tell us what that identity can do. First, does the reflected radiation still have enough power? Second, can its state set the argument for another interaction? A bound answers the first question for a specific family of inputs. The second remains open.

[Move the frequency](../examples/resonator.html) · [Independent radial calculations](../results/parity_scatter.txt) · [Powered optical mechanism](Resonator.md)

## Two gravitational channels

Work in the Schwarzschild exterior in units G = c = M = 1 with time factor exp(−iωt). Write F = 1−2/r, x = r+2 log(r/2−1), L = ℓ(ℓ+1), n = (L−2)/2, p = n(n+1)/3 for ℓ ≥ 2. The odd and even parity master fields satisfy

    (−∂x² + V±) ψ± = ω² ψ±
    V− = F (L/r² − 6/r³)
    V+ = 2F [n²(n+1)r³ + 3n²r² + 9nr + 9] / [r³(nr+3)²].

These are the Regge–Wheeler and Zerilli equations for linear vacuum perturbations. Compare [Berti, Cardoso and Starinets, Eqs. 14–15 and Appendix A](https://arxiv.org/abs/0905.2975) in the asymptotically flat limit. A mode incident from infinity has unit incoming amplitude, reflected coefficient r±, and only an ingoing wave at the future horizon. Use the same energy normalization on both parities.

Put W = p + 3(r−2)/[r²(nr+3)]. Expansion gives V± = W² ± ∂x W − p². The [Lean identities](../formal/Resonator.lean) check the cleared polynomials. Factoring the two operators in opposite orders shows that (∂x+W)ψ− solves the even equation. At either end W tends to p. Divide by p−iω to normalize the incoming wave. The horizon coefficient is unchanged. At infinity,

    r+ = [(p+iω)/(p−iω)] r− .

This agrees with [Dolan, Eqs. 6–9](https://arxiv.org/abs/0710.4252). No division by a vanishing reflection coefficient is required. For equal in-phase incoming modes the normalized imaginary cross term of the outgoing fields is

    Q = 2 Im(r+ conjugate(r−)) / (|r+|²+|r−|²) = 2f/(1+f²),    f = ω/p,

where returned energy is nonzero. This is a signed combination of coherent mode amplitudes in the stated basis. It requires a phase convention and a mechanism that can access both fields. There is no physical intensity differencer in the radial equations. Frequency and angular labels are unchanged, and the horizon carries the missing flux. A negative input would require another encoding or reversing the phase convention.

## A finite-packet energy bound

**If the normalized quadrature is at least 0.95, less than 0.15% of the incoming energy returns.** This holds for arbitrary positive-frequency wave packets with the same equal in-phase pair at every occupied (ℓ,m,ω), no wave incident from the past horizon, and energy and cross terms integrated over all times and angles. Normalize after integration. Do not arrange the incoming phase difference to supply the desired quadrature.

### Reflection from a single barrier

The odd potential is positive and has one peak outside the horizon. Its derivative has the sign of −2Lr² + (6L+18)r − 48, positive at 2 and negative at infinity. Write V₀ for the peak. For ω² > V₀ let k = √(ω²−V−). Decompose the solution and derivative as

    ψ = (a exp(−iθ)+b exp(iθ))/√k
    ψ′ = i√k (−a exp(−iθ)+b exp(iθ)),      θ′ = k.

Start from a unit-flux horizon wave. The conserved current gives |a|²−|b|² = 1. Differentiating gives b′ = (k′/2k) a exp(−2iθ), hence the growth of asinh |b| is at most |k′|/(2k). The total integral is log(ω/√(ω²−V₀)) because there is only one minimum. Taking the squared hyperbolic tangent gives the reflected fraction

    B = |b/a|² ≤ [V₀/(2ω²−V₀)]² .

This is the single-extremum bound of [Visser](https://arxiv.org/abs/quant-ph/9901030). Below the peak use B ≤ 1 from current conservation. Equal moduli transfer the result to the even wave.

### Uniformity and averaging

At fixed r the ratio V−/p² decreases with L ≥ 6. Its logarithmic derivative in L is 1/(L−6/r)−2/L−2/(L−2) < 0. For ℓ = 2 the maximum is at (9+√17)/4, where V₀ < 2/13 and p = 2. Hence V₀/p² < 1/26 for every order. It follows that

    B ≤ 1 / max(1,52f²−1)².

For 0 ≤ q ≤ 1 let g(q) = q/(1+√(1−q²)), the smaller positive-branch inverse of R, with g(0) = 0. The increasing branch of R is concave on [0,1] by differentiation, so g is increasing and convex. The cost H(q) = max(1,52g(q)²−1)² is convex by composition. For incoming energy measure dI and returned measure dJ = B dI, we have H(R(f)) dJ ≤ dI. Average using dJ and apply Jensen's inequality. With Q the packet quadrature, the result is

    total returned energy / total incident energy ≤ 1/H(Q).

No narrowband approximation enters this inequality. At Q = 0.95 it gives 0.001451 to six decimal places. At unit response the single-frequency ceiling is 1/2601. An exact unit average would require all returned weight at the maximizing frequencies, a null set for ordinary finite-energy spectra. The [integer checks](../experiments/resonance/parity_scatter.py) enclose the peak and give a conservative 1/666 bound at 0.95. Lean covers the potential identities, not the differential inequality or Jensen step.

## How much gets back in a numerical experiment?

The [SDK](../gravity_computer/parity.py) propagates both potentials from the ingoing horizon side without using the transformation between them. It matches against outgoing and incoming waves at a finite outer radius. For the outgoing solution exp(iωx)u, substituting a polynomial in 1/r into

    F u″ + (dF/dr + 2iω)u′ − (V/F)u = 0

fixes each coefficient by the preceding ones. Primes here denote radius derivatives. The complex conjugate supplies the incoming basis. The [raw data](../results/parity_scatter.txt) include power balance, both transmissions checked by code, and the absolute error in the complex reflection identity.

| ℓ = 2, dimensionless ω | Q | Reflected energy fraction, numerical |
|---:|---:|---:|
| 0.2 | 0.198 | 0.99913 |
| 0.4 | 0.385 | 0.31018 |
| 0.6 | 0.550 | 0.000660 |
| 1.0 | 0.800 | 5.31 × 10⁻⁹ |
| 2.0 | 1.000 | about 1.1 × 10⁻²⁰ |

The tiny last number comes from the reflected amplitude itself. Subtracting transmitted power from one cannot resolve it at this precision. Moving the inner boundary from −45 to −75, the outer radius from 50 to 110, the expansion order from 6 to 12 and tightening solver tolerances brings the two estimates close together. There is no certified numerical error at that scale. The proof uses the much weaker analytic ceiling.

For a mass of 1.98847 × 10³¹ kg, the ℓ = 2 peak is at p c³/(2πGM) ≈ 6.46 kHz, wavelength about 46 km. Even perfect division of the returned energy at the peak would give each child at most 1/5202 of the input if shared equally. The scattering is linear, so scaling an incident field cannot turn the frequency curve into amplitude restoration. Different backgrounds, rotation, auxiliary waves and active changes of the scatterer require new transfer laws.
