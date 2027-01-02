# Can the children tell which signal was sent?

A receiver can shine brightly even if none of the light carries a message. Run the same experiment twice. Keep every pump and every initial background field fixed. Change just the data pulse. Subtract the two fields reaching each receiver, including phase and time derivative. How much of the original difference survives?

**In a weak network of local cubic waves the difference falls at every step.** At the edge of the range proved here a link retains at most 7/17 of the input difference. Each of the four signals emitted by its two receivers retains at most 14/51. Even the combined norm of an entire binary generation tends to zero. The result allows diffraction, feedback, both frequency signs and initially occupied outputs. It concerns a specified wave equation. A separate calculation below bounds one scattering term of the vacuum Einstein equations.

[Change the depth](../examples/diffraction.html) · [Numerical record](../results/diffraction.txt) · [Run the SDK](../SDK.md#follow-the-difference-between-two-symbols)

## What can one field do to another?

Measure time as distance s=ct. Let each complex field satisfy

    (∂s² − Δ) uⱼ = k² Nⱼ(s,x,u)

in three unbounded spatial dimensions. Here k is a reference angular wavenumber. Each N is a sum of products of three fields or conjugates. Coefficients may vary in space and time. Their essential supremum norms sum to at most 14 per equation. In the data equation allow at most 6 and omit products containing the data field itself. Use identical coefficients in both trials. Draw a directed edge from every factor to the equation it drives. Count the shortest route, including shortcuts through pumps.

Why these numbers? In the [loaded fork](Budget.md) a link participates in three desired quartets of modulus below three and one exchange of modulus below five. The data participates in two desired quartets. Take N to be the derivative of that real quartic Hamiltonian with respect to the conjugate field. Acting on a slow envelope times exp[ik(n·x−s)] gives a leading wave operator −2ik(∂s+n·∇) on the envelope. Thus the wave model agrees with the transport coupling at the carriers. Away from them it keeps the flat wave operator but freezes the interaction coefficients. It cannot account for arbitrary derivative interactions, changing geometry or forward gravitational fields.

## The cost of overlap

Write A for the Fourier multiplier |p|, with unitary spatial Fourier transform. At any time split a state into the two signs and measure its size B in metres for a dimensionless field.

    u± = (u ± i A⁻¹ ∂s u)/2
    B² = ∫ |p| (|û₊|² + |û₋|²) d³p

Free propagation multiplies the parts by exp(∓i|p|s). The fourth power of a wave integrated over space and time measures how much opportunity there is for cubic interactions. For a single free sign this integral is at most B⁴/(2π).

To see the constant, square the wave and take the unitary spacetime transform. This gives 1/(2π) times the convolution of its two cone densities. Apply Cauchy–Schwarz at fixed total frequency τ and momentum ξ with weights |p| and |ξ−p|. The reciprocal weight integrates to

    ∫ δ(τ−|p|−|ξ−p|) d³p / (|p| |ξ−p|) = 2π   for τ>|ξ|.

In polar coordinates about ξ the angular delta leaves 2π/|ξ|. The allowed radial interval runs from (τ−|ξ|)/2 to (τ+|ξ|)/2. Integrating the weighted square over all totals gives B⁴. This is the cone calculation in [Foschi, section 5](https://arxiv.org/abs/math/0404011).

For a sum of both signs, the square has three parts supported in the future cone, outside both cones and in the past cone. Their interiors are disjoint. The middle part is twice the product. Hölder bounds the sum by (a²+4ab+b²)/(2π), where a and b are the two squared B norms. Since 3(a+b)²−2(a²+4ab+b²)=(a−b)², the free map E obeys

    ‖E(data)‖₄ ≤ C B,      C⁴ = 3/(4π).

A normalization check uses u₊=1/[|x|²+(1+is)²], whose initial transform is √(π/2) exp(−|p|)/|p|, and u=2 Re u₊. Their squared B norms are π²/2 and π². Both saturate the respective estimates. With signed radius r and r±s=tan(a),tan(b), the one-sign fourth power becomes the integral of (π/4)sin²(a+b) on the square (−π/2,π/2)². For the real sum multiply by 16 cos⁴(a−b). The [independent quadrature](../experiments/diffraction.py) returns 0.159154943092 and 0.238732414638 after normalization.

### Keep the source in the past

A source F contributes the integral of sin[A(s−r)] F(r)/A from the initial time to s. In the two signs, remove the free phases at s. The remaining state is the adjoint of E applied to the truncated source, times opposite unit phases and 1/2. The factor A⁻¹ comes from the B inner product. Duality therefore gives a bound C/2 times ‖F‖₄⁄₃ on B at each time. For the full integral without time ordering, applying E again gives C²/2 on the spacetime norm.

To impose time ordering on this last bound, bisect time repeatedly into intervals with equal shares of the integrated |F|^(4/3). At each split send the left source to the right target. Each ordered pair belongs to just one split, up to boundaries. Add a vanishing positive integrable time density before splitting to handle gaps in the source. At level j the 2ʲ target intervals are disjoint and each source contains at most 2^(−j−1) of the augmented mass. Sum fourth powers at that level and norms across levels. In the limit the extra factor is

    R = Σ 2^(j/4) 2^(−3(j+1)/4) = 2^(−3/4)/(1−2^(−1/2)) < 2.04.

This time decomposition is the Christ–Kiselev argument. For X=max(sup B, ‖u‖₄/C), a product source costs at most R C⁴/2 < 1/4 times the product of its three X norms. For B at a specified time the factor is just C⁴/2 < 1/8.

## How far does a change propagate?

Let M bound every channel's initial B in both runs and let λ=k²M²/4. Suppose λ ≤ 1/112. If M is zero the solution is zero. Otherwise the retarded integral map preserves the ball max X ≤ 4M/3, since 1+14λ(4/3)³ ≤ 35/27. Subtracting two cubic products gives three terms, each with one difference. The contraction factor is

    q = 3 × 14 λ (4/3)² = 224 λ/3 ≤ 2/3.

This proves existence and uniqueness in the ball for any finite network over the whole future. The fields scatter to free waves since the source tails tend to zero in L^(4/3). One can first prove the bounds on smooth compact data and extend by density.

Let m measure the initial data difference in B. Each other channel's X difference is at most q times the largest predecessor difference. The largest difference must therefore be at the data channel if any differ. Calling it x, all its predecessors are bounded by qx. Its smaller coefficient sum gives x ≤ m + (3/7)q²x. Follow shortest distances outward. At the last step use the cheaper fixed-time estimate.

    Distance d ≥ 1       B of difference / m ≤ qᵈ / [2(1−3q²/7)]
    Up to 2ᵈ channels    joint ratio ≤ (21/34)(2√2/3)ᵈ

The second line uses the square root of the sum of squares. At depth 64 it is below 0.014252. Every unit receiving projection obeys the same single-channel bound. A gate requiring at least 0.96 of the symbol difference cannot pass. Nonlinear decoding, an external amplifier, trapping, data-dependent coefficients or assigning a different number of channels to each bit would require a different test. Geometric depth alone can overstate the shortest distance.

### Convert a laboratory frequency to a bound

For a positive-frequency packet in a ball of radius ρk around a carrier of length k, assume the weak-wave energy convention E=c⁴∫|p|²|û|²d³p/(16πG) for unit tensor norm with the conjugate added. Then M² ≤ 16πGE/[c⁴(1−ρ)k] for a common energy ceiling E. A sufficient ceiling per channel is c⁴(1−ρ)/(448πGk). At 900 Hz and ρ=0.001 it is 4.5542 × 10⁴⁵ J. This is a mathematical threshold for a flat model. It gives no license to neglect curvature at that energy. At 4.77 × 10¹⁸ J the per-terminal difference ratio is at most about 2.4378 × 10⁻⁵⁵. There is no frequency restriction after entry.

## What follows directly from gravity?

Isolate the full-time, signed cubic radiation term S+H−D into R. In units of k the central spatial directions are (3,4,0), (−3,0,4), (3,0,4), (−3,4,0), all divided by five. Use the [on-shell Einstein contraction](Cubic.md#exact-local-response) with circular tensors of Frobenius norm one. Restrict all three free inputs and the outgoing test function to their spatial balls of radius ρk. At the centers the invariants s,t,u divided by k² are 68/25, 32/25, 36/25. Each is twice a difference of a frequency product and a spatial dot product, so changes by at most e=8ρ+4ρ². The modulus s³/(4tu) is bounded by k²V with

    V = (68/25+e)³ / [4(32/25−e)(36/25−e)] < 2.787     at ρ=0.001.

The outgoing positive-sign coefficient tested in the B inner product is a fourfold Fourier integral. Its measure contains the delta functions for total frequency and momentum. The retarded sine gives 1/2 in modulus after the test weight cancels the output inverse frequency. The three spatial transforms and time integral leave (2π)⁻². Take absolute values before pairing the two incoming and two outgoing factors.

For each pair the reciprocal cone integral above is much smaller on the balls. At fixed ξ, project onto the plane perpendicular to the central direction difference. The projection has area at most πρ²k². Along its normal the derivative of |p|+|ξ−p| is at least L=√(68/25)−4ρ. Normalizing either momentum changes its direction by at most 2ρ and the intersection of the balls is convex. Thus at most one root contributes on each line. Both momenta have length at least (1−ρ)k. The pair integral costs at most πρ²/[(1−ρ)²L].

Cauchy–Schwarz on each pair and then on the totals bounds the outgoing B difference divided by m by

    k² M² V ρ² / [8π (1−ρ)² L] < 2.526 × 10⁻³⁶

for the 900 Hz example with both pumps capped at 4.77 × 10¹⁸ J. This estimate keeps the varying on-shell vertex and arbitrary spectral phases. It covers one perturbative term in the specified output ball. Inserting it recursively as a bound on the full nonlinear field would assume control over intermediate off-shell propagation and other terms that we do not have.

## Check the two loaded children numerically

Use the sixteen directions and nine quartets of the loaded fork with roll tangents −1 and −5/3. Set kW=6 and peak field 0.004. In units W,W/c, Gaussian pumps of width one focus at time zero for the parent and three at each receiver. Initialize by free backward evolution to −2, end at 5. At 900 Hz this means W≈318 km, a 954 km flight and a 7.43 ms run. These broad Gaussian spectra are separate from the narrow SI example. The spatial gradient integral of a focused Gaussian gives a formal energy c⁴ W h² π^(3/2) (36+3/2)/(16πG) per incident field. The carrier contributes 36 and the three envelope derivatives contribute one half each. This gives 2.56 × 10⁴⁵ J per pulse, or a mass equivalent of 2.85 × 10²⁸ kg. Delivering each in one W/c would require about 2.41 × 10⁴⁸ W. The compactness 2GE/(Wc⁴) per pulse is about 0.000133. This ratio alone cannot exclude a trapped surface. No known apparatus supplies the ten fields.

Factor out each spatial carrier. Momentum matching cancels those phases in every local product. At envelope wavevector p evolve exactly with oscillator frequency |6n+p| between midpoint source kicks to the velocity. The signed charge −Im ∫conj(u)∂s u is the difference of the two sign actions. Sum it over all channels and separately form data minus links plus terminals. The quartet symmetries conserve both quantities. Neither equals the sum of both sign actions used in B².

The [periodic simulation](../gravity_computer/diffraction.py) gives terminal ratios from 5.9507 to 6.6007 in units of 10⁻⁹ on a cube of side 18 with 32 sites per axis and 192 steps. The first link has total ratio 8.1406 × 10⁻⁵ and negative-sign norm 1.4664 × 10⁻⁷. On side 14 with 24 sites doubling 96 steps changes the six ratios by at most 0.00050%. Changing from there to the larger cube changes them by less than 0.004%. The coarser 16-site mesh differs by up to 2.48%. Both charge errors stay below 10⁻¹⁰. Removing the seed or disconnecting the child pumps leaves all terminals dark.

Only the envelopes are periodic. The full carriers generally give quasiperiodic boundary conditions. The larger box also changes the mesh spacing, so the comparison cannot isolate boundary error. Aliasing remains possible. The proof uses free space. A decisive gravitational extension would need a bound on the retarded derivative terms through the intermediate wave, including the near-forward part, and an estimate of the geometry produced by the pumps.
