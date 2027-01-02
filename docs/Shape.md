# Which part of a wave can a pump use?

Imagine sending a round pulse into two crossing pump beams. Near the center all three waves meet. A little to the side they spend less time together. Even when the direction and frequency match exactly, the outgoing pulse is narrower than the one we sent.

Follow the outgoing field into a second crossing. With one fixed turn repeated indefinitely, **no square-integrable shape can reproduce itself with nonzero amplitude** in the model below. Alternating the turns keeps Gaussian widths bounded on every branch. A separate calculation shows why that geometric success still leaves an amplifier to build.

[Follow a packet](../examples/shape.html) · [Exact checks and quadrature](../results/pump_shape.txt) · [Run the experiment](Reproduction.md)

## From a local wave equation to a received field

Use the [six directions](Exchange.md) of the equal-frequency experiment. Pick either output R with its own pump H. The shared pump is S and the incoming data wave is D. These unit vectors satisfy S+H=D+R. Work with positive helicity and carrier exp(ik(n·x−ct)), k=2πν/c. Simultaneously negating all covectors relative to the positive-time phase convention leaves the two-derivative interaction unchanged. Keep the same complex screen tensors.

In the [harmonic expansion](Resonance.md#from-the-metric-to-the-source), the mixed residual at R is k² V S₀ H₀ conj(D₀) times the product of envelopes, with |V|=4913/1800 in the unit tensor convention. The signed legs are S, H and −D. The minus sign on D conjugates its phase. The wave equation has the negative residual on its right. Acting on a slowly varying envelope times the carrier, its linear left side gives 2ik(∂ct+R·∇) times the envelope to first order. This determines the radiation along the outgoing ray, initially empty.

Set τ=ct/W and Y=x/W−Rτ. Each pump has amplitude profile exp(−|Y|²/2) in its own moving coordinates. Write f for the incident profile. The leading source integral, apart from a constant, is

    ∫ exp(−[|Y+aτ|² + |Y+bτ|²]/2) conj f(Y+vτ) dτ
    a = R−S,   b = R−H,   v = R−D = a+b.

Since |R−a−b|=|R−a|=|R−b|=|R|=1, a·b=0. The sum inside the exponential is exactly |Y|²+|Y+vτ|². Here |v|²=68/25 on either arm. Define w=v/|v|, Y=p+sw with p perpendicular to w, and g(s)=π^(−1/4) exp(−s²/2). Integrating over the line gives the following field in the child frame.

    (T_w f)(p+sw) = exp(−|p|²) g(s) ∫ g(t) f(p+tw) dt
    f_child(y) = i kW V S₀ H₀ √π/(2|v|) × exp(2iγ) × (T_w conj f)(U y)

Here U maps D to R, γ is the roll in the [screen convention](Handoff.md), and the incident amplitude is included in f. The phase uses synchronized origins on the central ray. Additional carrier delays must be included separately. Only one coordinate is projected onto a Gaussian. The other two coordinates retain a weighted image of the signal. An ideal [coherent disk measurement](PacketLink.md) returns a single number and has a different response.

This is a first, undepleted interaction with translated envelopes and the tensor coefficient frozen at the carrier. Both empty slots can be evaluated at this order. Exchange involving a generated wave requires another interaction. No forward shifts, diffraction, unwanted branches or lensing are included. For a free Fourier component displaced by q from kn, the frequency error divided by c is at most |q|²/k for |q|≤k/2, by rationalizing the square root. On offsets of order 1/W the phase error over distance L is thus of order L/(kW²). Separated crossings suggest W ≪ L ≪ kW². Gaussian tails extend outside any such window. These estimates give no global error bound on the Einstein evolution or an infinite circuit.

## A turn that keeps squeezing one axis

Remove the scalar multiplier. The operator T has norm one. Cauchy–Schwarz gives the upper bound and inputs g(s) concentrated transversely near zero approach it. No nonzero input attains equality. For a round Gaussian the peak survives, the norm falls by 1/√3 and the normalized overlap with the input is √3/2.

A rotation U fixes an axis ℓ. Since UD=R, ℓ is perpendicular to R−D. At height z along this axis the child map is exp(−z²) times the same two-dimensional real operator A followed by conjugation. On a repeated path the peak-normalized round seed narrows along ℓ to width 1/√(1+2n) after n crossings.

**Even a specially shaped input cannot restore itself up to a nonzero scalar.** Suppose the normalized map sends f to λf with λ nonzero. Apply it twice. Each nonzero slice f_z must be an eigenvector of A² with eigenvalue |λ|² exp(2z²). When the two selected lines cross, the plane operator squared is compact. The Gaussian kernel below is square integrable, with bounded projection and embedding on the two sides. A compact operator has at most countably many nonzero eigenvalues. The allowed heights therefore have measure zero. If the lines are parallel, the plane square is multiplication by exp(−2x²) in the transverse coordinate times projection onto g in the other. It likewise has no nonzero eigenvalue on square-integrable functions. This argument covers complex profiles, including those with nodes. A zero output is easy to arrange with an odd incident profile.

## How much can two crossings keep?

Put both lines in one frame. Their cosine is c₀=wᵢ·Uᵢwⱼ, d=1−c₀². On the plane they span, use x,y for the signed transverse coordinates at the two crossings. The longitudinal coordinates at their intersection are (x−c₀y)/√d and (y−c₀x)/√d up to sign. Changing variables contributes 1/√d. After removing the unit g embeddings the kernel is

    K(x,y) = exp(−[(2+d)(x²+y²)−4c₀xy]/(2d)) / √(πd).

The remaining height contributes exp(−2z²). Put B=√(d(8+d)). Completing the square gives a positive eigenfunction exp(−Bx²/(2d)) with eigenvalue √[2/(2+d+B)]. By symmetry the same function gives the upper bound by the weighted Schur test. Concentrating near zero height approaches that norm in three dimensions. The parallel limit has norm one.

For either roll schedule below, the maximum absolute cosine among the eight adjacent choices is 205/221. Thus the sharp worst pair norm lies between 0.789909 and **0.789910**. The [independent quadrature](../experiments/pump_shape.py) gives 0.7899096425. Over 2m crossings the selection factor is at most this upper bound raised to the power m. This is an amplitude norm. Squaring gives the energy fraction at equal carrier frequency before pump multipliers.

## A way to keep a finite width

Write a centered real profile as exp(−yᵀKy/2) with K positive definite. Completing the square in the line integral gives

    A = I+K,     peak factor = √[2/(wᵀAw)]
    K′ = Uᵀ [I + A − AwwᵀA/(wᵀAw)] U.

Use the half-angle tangent of the roll, with the two entries for arms one and two respectively. Alternate (3,1) and (1,−1) at successive depths. For a round start every principal width stays above 1/√17 pump radii. From step nine on all exceed 1/√12, even from an arbitrary positive definite K.

To see why, write the same update as a minimum,

    yᵀK′y = |y|² + min_t [ |Uy+tv|² + (Uy+tv)ᵀ K (Uy+tv) ].

This shows monotonicity in K. For three successive turns use a single frame. Form the matrix with columns v₁, U₁v₂, U₁U₂v₃. Both starting parities and all eight arm choices give absolute determinant at least 22528/40625. For any endpoint X choose the three shifts to reach zero at the start. The shifts are minus the inverse matrix applied to X. If Lⱼ is the first j columns times the first j rows of the inverse, the intermediate positions are L₁X and L₂X. The cost is at most

    Xᵀ [ I + 2 L₁ᵀ L₁ + 2 L₂ᵀ L₂ ] X.

Its matrix is strictly below 93I by exact leading principal minors. Rotating the endpoint back preserves this bound. Starting six further steps at 93I bounds every continuation by 12I, checked with the same rational test for both parities and all 64 words. Apply this certificate to the last nine steps of any path. Direct checks from I cover depths one through eight. All lower bounds K′≥I follow from the minimum.

For a periodic word returning to the same roll parity, iterate the period map from I. The sequence increases in matrix order and is bounded, so continuity gives a periodic Gaussian shape. The scalar still decays. The proof concerns a path or a family of admissible widths. It establishes neither a common exact profile for both children nor the absence of extra resonances in a tree.

## Can the branches fit?

Even perfect control of each width leaves a geometric cost. Suppose all 2ⁿ receivers at depth n must operate simultaneously in separate balls of radius r in flat space, with every hop of length at most L. All those balls lie inside a ball of radius nL+r around the source. Comparing volumes gives

    L ≥ r (2^(n/3) − 1) / n.

Thus fixed separation and a fixed upper flight length cannot serve a full binary tree at arbitrary depth. Increasing the flight eventually conflicts with the small diffraction phase assumption at fixed k and W. Reusing stations at different times, overlapping modes and routing a bounded number of signals pose different questions. The interactive experiment follows one path. It does not allocate space for its siblings.

## Put the pump in SI units

For a real metric equal to a unit circular tensor times h times the Gaussian and carrier, plus its conjugate, the weak-wave energy density averages to c²ω²|h|²/(16πG) times the squared envelope. Integrating gives E=√π c²ω² W³ |h|²/(16G). At 900 Hz and W=10⁹ m the wavelength is 333 km and W/c is 3.34 s. At |h|=10⁻²¹ one pump carries about 4.77 × 10¹⁸ J with peak plane power 8.07 × 10¹⁷ W. Two such pumps give a multiplier of only **2.7665366 × 10⁻³⁸**.

Define C=2GE/(c⁴W) for each pump. Eliminating strain gives a multiplier 4|V|√(CₛCₕ)/(|v| kW). At this width unit coupling would formally require geometric mean C about 2,849. That extrapolation contradicts weak backreaction. It does not predict a horizon for directed radiation. The [loaded calculation](Budget.md) evolves finite pumps and the seed together with both children. It permits real diagonal phase shifts. Deriving them and retaining diffraction and stress in a common metric remains open. A fixed scalar gain inserted after each integral would assume the missing physics.
