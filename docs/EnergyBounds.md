# Can pulse shaping pay for two receivers?

**In the selected weak gravitational channel, narrowing the spectra hurts even with optimal timing.** Fix the incoming energies. Divide the spectral radius by two. The uniform upper bound on each output amplitude drops by 128. There are smooth packets attaining this seventh power of radius at both receivers, even when the receivers are many pulse widths away. The prefactor in the upper bound is deliberately loose.

[Change bandwidth and pump energy](../examples/energy.html) · [Reproduce the constants](../experiments/resonance/energy.py) · [Inspect numerical controls](../results/delay.txt)

~~~text
           one variable signal + three shared auxiliary waves
                                   │
                         four-wave interaction
                                   │
                       same retarded radiation
                            ╱             ╲
                three local waves       three local waves
                        │                       │
                  output band −           output band +
~~~

This is a test of transmission. The outgoing amplitudes are coefficients in a formal expansion of the vacuum equations. Multiplying them by arbitrarily large input energies does not extend the validity of perturbation theory. The estimates cover no feedback, finite-amplitude remainder or full logic gate.

## Precisely which waves?

Use dimensionless lab covectors (time, x, y, z) with time component k₀ = ±|p| for spatial momentum p. A signed half contributes the integral of a(p) exp(i k·X) in d³p, with two TT polarizations and its conjugate added for a real field. The four shared centers are the negatives of

    k₁ = (1,  1, 0, 0)       k₂ = (1, −1, 0, 0)
    k₃ = (−2/3, 0,  1/√3, 1/3)
    k₄ = (−2/3, 0, −1/√3, 1/3).

Their signed subtotal is −K = (−2/3,0,0,−2/3). For each side σ = ±1 the three local centers are Mσ applied to k₁, k₂, k₄. Mσ rotates about x by −120°, about z by σ45°, then acts with u = k₀−z, c = −σ/8, d = 1/4 and h = cx+dy+(c²+d²)u/2 by

    (k₀,x,y,z) ↦ (k₀+h,x+cu,y+du,z+h).

This sends k₃ to −K and produces output Rσ = Mσ K. The [signed packet derivation](FinitePackets.md) gives the harmonic tensor recursion, signs and polarization quotient. The TT representatives are spatial in the lab for the shared leaves and spatial in the local frame for each fresh leaf and readout. Lab TT also satisfies the component bounds. All spectral measures are in the lab.

Each of the seven inputs has support in a spatial ball of radius 0 < r ≤ 0.001 about its signed center. The output has radius at most 7r. The [signed count enclosure](../results/packet_support.txt) separates every different net count through order seven by more than 0.04 in at least one component. Even 14r is smaller. The selected count uses seven distinct labels, so no repetitions can contribute to that count at this order. This does not separate all higher orders.

## An amplitude estimate uniform in delay

Define N(a) = ‖ |k₀| a ‖₂ with the Euclidean norm of both polarizations. If Aσ is the complete outgoing mixed coefficient in this band, then

    N(Aσ) ≤ 1.3 × 10¹⁹ r⁷ N(a₁) ··· N(a₇).

Arbitrary complex square-integrable profiles, polarization mixtures, translations and chirps are allowed. In particular, there is **no upper limit on peak spectral density**. The result also bounds the change in the response to a change in a single input by multilinearity. A bound for simultaneous errors follows by replacing inputs one at a time.

### 1. Pair waves crossing at an angle

Pair the frequency-weighted output with an arbitrary unit L² test. Reflect the test momentum to get an eighth leaf. The outer −iπ/R₀ becomes −iπ. Integrate the eight leaf spectra against the four conservation deltas. The remaining symbol has the form

    B + F / ( |P_space|² − (P₀−i0)² ),

where P is the four-leaf subtotal. B includes every diagram without the internal parent field. F is the composition of two quartic residuals with the entire first tensor inserted at P, including off-shell components. No polarization projection is inserted there.

Write U(a) for the free wave integral. Pair leaves (1,2), (3,4), (5,6), (7,8). Throughout each pair the derivative difference of the signed frequencies along the central difference of their unit directions is at least d = 8/5 in magnitude. This uses |Δ(p/k₀)| ≤ 2|Δp|/|k₀ center| including the test radius 7r. With unit leaf norms,

    ‖U(a) U(b)‖₂ in spacetime ≤ H r,       H = (2π)² √(π/d).

Indeed the Fourier convolution eliminates one spatial variable. Along the chosen axis the remaining time delta has at most one root on the convex intersection of the two balls. Its transverse area is at most πr² from the smaller ball. Cauchy–Schwarz on that fiber followed by integration of the squared data and Parseval proves the estimate.

### 2. Treat the retarded pole before taking absolute values

For the regular symbol one may replace spectra by their absolute values in the conservation integral. Bound one pair in each quartet as above and two remaining waves by (4π/3)¹ᐟ² r³ᐟ² each in supremum norm. Each quartet has spacetime L² norm at most H(4π/3) r⁴.

For the singular symbol begin with products of one-leaf factors. Each quartet has a pair without the test. Its spatial Fourier support has radius 2r. Spatial Fourier inversion and Cauchy–Schwarz put that pair in L² in time with values in spatial L∞ at extra cost J r³ᐟ², with J² = (32π/3)/(2π)³. The other pair stays in spacetime L². Thus the quartet is in L¹ in time with values in spatial L² with bound H² J r⁷ᐟ².

Regularize the propagator by replacing 0 with η > 0. Its time kernel at fixed spatial momentum is

    1(t > 0) exp(−ηt) sin(ρt)/ρ,          ρ = |P_space| ≥ 2/3 − 4r > 0.66.

Duhamel integration takes the first quartet to L∞ in time with values in spatial L² at cost at most 1/0.66. Pair with the other quartet. The bound survives η decreasing to zero by dominated convergence. Replacing the pole by its absolute value inside the frequency integral would instead give a divergent estimate.

### 3. Justify separation for the tensor multiplier

A pointwise bound on F alone would not justify step 2. Represent a scalar multiplier as a sum of products of bounded one-leaf functions and charge each product the product of its suprema. Add these costs. Multiplication costs at most the product of costs. Entries of a TT basis contracted with two-component unit data cost at most one, since for orthogonal screen vectors e,f the sum of squares of the two basis entries at i,j is (eᵢ²+fᵢ²)(eⱼ²+fⱼ²). The same identity applies to transformed screen vectors. Each spatial part of a row of Mσ or the transpose of its inverse has squared length ≤17/16 by Lorentz orthogonality and the first column. Hence transformed entries cost at most 17/16 and dual entries 17/32.

For subtotal center q on m leaves each component perturbation costs at most mr. The variation of its Minkowski square costs at most

    Δ = 2mr Σ |qμ| + 4m²r².

Consequently its inverse away from the parent pole has cost at most 1/(|q²|−Δ) by a geometric series. The [integer enclosure](../results/energy.txt) finds all 118 margins above 0.0697. For the second quartic the composite leaf still counts as four leaves. The code majorizes every connection, inverse metric, gauge and Ricci contraction by adding positive terms and rounding upward. It sets the field at the parent mask to zero for B, retaining the nonlinear connection there. The summed costs after projection satisfy

    F cost ≤ 782461699255949        B cost ≤ 710526381882346348.

At fixed η the absolutely summable expansion can be integrated term by term. The uniform time bound permits the limit term by term. Start with smooth spectra and extend by density. The conservation deltas supply (2π)⁻⁴. Including the outer π, the costs are multiplied respectively by

    π H⁴ J² / ((2π)⁴ × 0.66) r⁷ < 3900 r⁷,
    π H² (4π/3)² / (2π)⁴ r⁸ < 109 r⁸.

The product of the seven minimum absolute frequencies exceeds 1/4. Substitution proves the asserted weighted inequality.

## Why the seventh power is sharp

Take real smooth nonnegative bumps supported in unit balls and positive near zero, scaled on all eight leaves by r⁻³ᐟ² at radius r. Use the plus, plus, cross, cross shared screens, plus, plus, cross fresh screens and a plus test. Translate the two fresh triples and corresponding tests to the respective receivers at time τ and z = −τ with fixed transverse offsets. This gives phase exp(iτ(P₀−P_z)) times a transverse factor tending to one. Both receivers use the very same parent.

The map from each quartet to its four-component sum has full rank, because two frequency gradients differ. After scaling the leaves, take coordinates consisting of total momentum relative to its center divided by r, parent spatial offset divided by r and s = (P₀+ρ)/r. These eight constraints have full rank uniformly near the centers. Local smooth changes of variables and a partition of unity give compact densities converging smoothly as r tends to zero. The conservation deltas remove four powers. The pole removes one more. Thus 24−12−4−1 = 7 powers remain. The other half of the propagator and B cost order r⁸.

Choose τ = r⁻³ᐟ². The phase is exp(iτrs) times exp(−iτ(ρ+P_z)). Since ρ+P_z = |P_transverse|²/(ρ−P_z), the second factor tends to one while τr diverges. Against the smooth densities the integral of exp(iτrs)/(s−i0) converges to 2πi times evaluation at zero. This follows by Fourier inversion of the positive-time step and uniform rapid decay of the transformed densities. Reversed delay gives zero in this limit.

On that fiber the central numerator is −196σ, the remaining weight is positive near the origin and 1/(2ρ) tends to 3/4. The dual response divided by r⁷ has a nonzero limit on each side. Unit weighted normalization changes only constants. This proves sharpness for separated centers. It gives no useful numerical lower bound at a specified finite radius.

### Two time scales in a solvable limiting model

In the tangent integrals take normalized Gaussians π⁻³ᐟ⁴ exp(−|x|²/2) on each scaled leaf. This calculation uses infinite support only in the limiting linear constraints. Let D differentiate the total four-momentum, v differentiate P₀−P_z, and W differentiate the two transverse parent components in 24 spatial variables. Let Π be orthogonal projection onto the kernel of the rows indicated by its subscript. The plateau of the weighted test pairing divided by r⁷, with unit unweighted input norms, is

    −196σ π (3π/2) π⁻⁶ (2π)¹⁹ᐟ² / √det([D;v][D;v]ᵀ) ≈ −843775.26 σ.

* At fixed dₜ = τr the ratio to the plateau is the normal CDF at dₜ ‖Π_D vᵀ‖ ≈ 2.21939 dₜ. Differentiate the Gaussian pole integral in dₜ and use the half residue at zero.
* At fixed t = τr² > 0 the pole has settled. The transverse phase tends to exp(−3it|Wx|²/4). The ratio is the product over eigenvalues λ of W Π_[D;v] Wᵀ of (1+1.5itλ)⁻¹ᐟ² with square roots continuous from one. The eigenvalues are about 1.95593 and 2. Its magnitude falls as 1/t.

The [calculation](../experiments/resonance/delay.py) compares integration of the principal value and angular averaging against these formulas. It also compares all tensor components for sixteen detuned configurations. The two limiting curves describe different scalings. Multiplying them at finite r would require an additional error analysis.

## What would the pumps cost?

For high frequency f define L = c/(2πf), E₀ = π² c⁴L/G and Eᵢ = E₀ N(aᵢ)². This uses the free TT energy c²/(64πG) times the volume integral of |∂ₜh|² + c²|∇h|², including both conjugate halves. Counterpropagating cross terms cancel between the two squares. Select any one shared input as the variable signal. Hold the other nine fixed with combined energy E. Write g for the smaller of the two ratios of output N to incident signal N. The same inequality holds for differences with fixed pumps.

    g ≤ 1.3 × 10¹⁹ r⁷ [E/(6√2 E₀)]³.

Indeed if the common triple has budget p and the two local triples have budgets a ≤ b, equal sharing maximizes the product in each triple. Then 8pa ≤ (p+a+b)² since the difference is (p−a−b)²+4p(b−a). The largest such upper bound occurs with half the energy shared and a quarter at each receiver. This optimizes the estimate. It does not predict a physical optimum.

**Independent free-link test.** Suppose instead that the link has already emerged as a free wave within radius 4r of −K. Allow r ≤ 10⁻⁷ and fix the fresh polarization screens to plus, plus, cross. Use the [interval bound](../results/packet_support.txt) of 40 on the two-by-two source norm. Pair the link with the low fresh wave along z (derivative gap above 1.8) and the lower-frequency high wave with the reflected test along y (gap above 1.2). Bound the last fresh wave in supremum norm. The product of the four minimum frequencies exceeds 0.95 × 1.12 × 0.55 × 0.66. Thus the weighted coefficient is at most

    40π² √(4π/3) r⁷ᐟ² / (√(1.8 × 1.2) × 0.95 × 1.12 × 0.55 × 0.66) < 1424 r⁷ᐟ².

With E now the combined energy of six fresh inputs, g ≤ 1424 r⁷ᐟ² [E/(6E₀)]³ᐟ². This gives the full incident link to both receivers for an upper bound. It assumes no physical splitter. The signal in this comparison is different from the shared input in the seven-wave estimate.

| At f = 900 Hz | Radius | Combined auxiliary energy necessary for g ≥ 1 | 2GE/(c⁴L/r) at that floor |
|---|---:|---:|---:|
| Seven inputs per response | 0.001 | 2.29 × 10⁵¹ J | 0.712 |
| Seven inputs per response | 0.00001 | 1.06 × 10⁵⁶ J | 331 |
| Seven inputs per response | 10⁻⁷ | 4.92 × 10⁶⁰ J | 153,467 |
| Free link and three fresh waves | 10⁻⁷ | 6.47 × 10⁶⁴ J | 2.02 × 10⁹ |

Both floors scale as r⁻⁷ᐟ³/f. A reference size L/r scales as r⁻¹/f. Changing f alone cannot improve this compactness comparison. For r = 0.001, L/r ≈ 53,000 km and L/(rc) ≈ 0.177 s. Delivering the floor in that time would require a mean incident power of about 1.29 × 10⁵² W at perfect generation efficiency. The spectrum imposes no upper limit on source size or duration. The ratio in the table compares scales only. Distributed moving radiation requires actual constraint data, energy balance, causal evolution and a trapped-surface search.

## Verification and next test

The [Lean file](../formal/EnergyBounds.lean) verifies polynomial identities, exponent arithmetic and an integer budget inequality. The functional analysis is an analytic argument. Integer enclosures certify the finite majorant calculation subject to its stated recurrence. Gaussian tests and [SI calculations](../gravity_computer/energy.py) are numerical. The single-pole proof cannot be extended by allowing a denominator margin to vanish.

## Where does a competing route open?

A different group of three waves can satisfy the radiation condition while the final output is also null. For the seven selected labels, the first additional proper cone enters at a common spatial radius strictly between **0.0120 and 0.0123**. Number shared leaves 1 through 4 and fresh leaves 5 through 7. On the negative side the new subset is {1,3,7}, on the positive side {2,3,7}. The output can vary over the 7r ball. No exact center match is asserted. At these widths the narrow-band isolation proof for other signed counts no longer applies.

The [interval program](../experiments/resonance/cones.py) checks the following argument for both sides.

1. For each of the 118 proper masks excluding singletons and the parent, set D = |q_space|−|q₀| for the subtotal q of m leaves. The change is at most 2mr. Whenever this fails to separate the sum from zero, both central magnitudes exceed mr.
2. Let b = −sign(D), u = q_space/|q_space| and e = sign(q₀) at the center. The gradient for each leaf is u−e nᵢ. Bound b times the change by r times the sum of gradient lengths plus r²/2 times a curvature bound. Include m²/(|q_space|−mr) only if b is positive. Include 1/(|kᵢ₀|−r) only if −b e sign(kᵢ₀) is positive. This uses convexity of the Euclidean norm and its Hessian norm 1/|x|. The [enclosures](../results/cones.txt) exclude all masks through 0.0120 and the other 117 through 0.0123.
3. For each indicated triple, move its momenta an equal distance along their respective unit gradients of D. The inner gap crosses zero between 0.0122 and 0.0123. Fix a root. Move the remaining four by a common distance along their unit gradients of the full gap at the original centers. Recompute all signed frequencies. Uniformly over that inner interval, the full gap starts below −0.0515 and ends above 0.0090 at distance 0.0123. Continuity supplies a root strictly inside the outer interval. The output frequency is positive and the inner frequency negative.

Each indicated triple overlaps the shared parent without containing it or being contained in it. In any interaction tree two subtrees are nested or disjoint. Hence no single tree contains both poles.

### Does the tensor coupling survive?

**Yes at the specified joint radiation state.** The two sign changes persist within 10⁻¹⁶ of the inner displacement 0.012227078969340277 and 10⁻¹⁵ of the outer displacement 0.010406375631509850. Independent numerical root finding gives an output spatial displacement of about 0.02041 and a parent square of about −0.00475. The interval check places the parent square below −0.004 throughout the witness box. Each side has its own witness. They are not a simultaneous ten-packet construction.

Use spatial TT in the lab for every input and the output. Project the y seed on the four high screens (plus inputs) and the x seed on the other three (cross inputs) and the output. Orient the second axis by n crossed with the first. Insert the entire three-input residual into the five-input residual with the remaining four waves. Enclosing all proper inverses, both residuals and the output contraction in the root boxes gives

    19.954 < σ F_plus < 19.956        178.764 < F_cross < 178.765.

These are numerators multiplying the inner retarded inverse, before the final outgoing normalization and packet integration. All trees containing this triple are selected by the coefficient of that inverse. The [independent numerical test](../tests/test_cones.py) evaluates the full seven-input recursion at artificial inverse values +1 and −1, halves the difference, and compares with the composition. It also checks the harmonic constraint and projects the internal tensor to a spatial TT representative before repeating the outgoing measurement. With fresh waves and output screens instead transported from the local frame, the numerical test gives approximately (−170.74494 σ, −256.02293). Only the lab-screen values have interval enclosures.

The next test is to integrate both routes at finite delay with the actual spatial phases. The three-wave interaction uses a fresh receiver wave together with two parent waves. At large separations that overlap may be strongly suppressed. A nonzero numerator alone says nothing about restoration.
