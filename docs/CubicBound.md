# An all-delay estimate for a retarded cubic cascade

A pulse can be arbitrarily long or chirped even in a small spectral ball. The main difficulty in bounding a two-stage response is the intermediate free wave. Taking its absolute value in frequency space gives a divergent integral. Instead we bound the strength of the source in spacetime boxes and sum the propagation between those boxes.

## Statement and conventions

For the [unit-frequency geometry](Cubic.md), let r be the lab spatial cap radius, 0 < r ≤ 0.001. Take arbitrary complex L² spectra with two TT components on each incident cap. Use the harmonic vacuum recursion with outgoing time convention exp(i k₀T) and the retarded prescription at the shared subtotal. The complete signed fifth-order outgoing amplitude A satisfies

    N(A) ≤ C r⁴ ∏ N(aᵢ),       N(a) = ‖ |k₀| a ‖₂.

The constant is independent of r, timing, phase and shape. The [explicit estimate](Crossings.md) gives a numerical constant with a logarithmic loss in radius. The argument here gives the sharp exponent without a numerical constant. The proof below is analytic. The [compact pulse construction](Cubic.md) gives a matching fourth power at both receivers. The explicit pump budget in that construction uses a separate one-stage inequality.

Test the weighted output with a unit L² spectrum supported within 5r of its center and reflect the test to the opposite sign. The outer 1/k₀ cancels. The resulting integral has six three-dimensional leaf spectra, four conservation deltas and a symbol B + F G, where G is the retarded inverse at the first three leaves. Every other proper inverse has a smooth denominator bounded away from zero. The [exact calculation](../results/cubic_exact.txt) gives strict margins on the closed balls.

It suffices to consider products of individual scalar leaf factors bounded by one, times either 1 or G. Indeed each entry of B and F with external screens is smooth in separately rescaled leaf coordinates on slightly larger balls, uniformly in r. Cut off in a fixed box and use the absolutely summable Fourier series there. Repeated integration by parts bounds the coefficient sum uniformly, including the composite leg in F. At positive damping the expansion is termwise valid. Bounds independent of damping justify passage to the limit. Start with smooth spectra and extend by density. Unweighted norms are equivalent here since the frequencies stay near unit magnitude.

The regular term costs O(r⁵). Use two transverse pairs in spacetime L² at cost O(r) each by the pair estimate in [EnergyBounds](EnergyBounds.md) and two single waves in L∞ at cost O(r³ᐟ²) each. The rest of this proof concerns the pole term.

## Normalize the six waves

Write p = pᶜ + r ξ. Remove the central modulation and use scaled spacetime coordinates (t,x) = r(T,X). Each normalized leaf gives r³ᐟ² times a wave

    uᵢ(t,x) = ∫ aᵢ(ξ) exp(i x·ξ + i t φᵢ(ξ)) d³ξ,
    φᵢ(ξ) = [k₀(pᶜ + r ξ) − k₀(pᶜ)]/r = nᵢ·ξ + O(r).

The spectra occupy fixed balls and have unit L² norm. The error is O(r) in every fixed derivative norm on a slightly enlarged ball. In each triplet the three unit velocities nᵢ are distinct and hence noncollinear. Use smooth spatial frequency cutoffs on the internal propagator equal to one on the support of the source sum. Its central spatial frequency has length one. The two time-domain half-waves from the sine kernel have bounded smooth amplitudes including 1/(2ρ). Their scaled phases have gradient bounded uniformly and Hessian with two transverse eigenvalues comparable in magnitude to r. The total power outside the scaled pairing is

    r⁹ from the leaves × r⁻⁸ from the two spacetime integrals
       × r³ from the spatial kernel = r⁴.

It remains to bound the scaled pairing uniformly. Put L = 1/r in scaled coordinates. This L is a box size, independent of the SI length convention.

## Local overlap of three crossing waves

Tile spacetime by boxes Q of side L with centers (t_Q,x_Q) on common time slabs. Let

    mᵢ(Q)² = ∫ w((y−x_Q)/L) |uᵢ(t_Q,y)|² dy,      w(z) = (1+|z|²)⁻⁶.

For one slab the cutoff free propagator is a translation by the central velocity composed with a kernel bounded by C_N (1+|x|)⁻ᴺ for any fixed N, uniformly in L. This follows by factoring off the linear phase and differentiating the smooth cutoff multiplier. The same holds backward. Thus the weighted mass at any point of Q is comparable to that at the center, by weighted convolution and the bounded displacement in units of L.

**Pair estimate.** For each pair of distinct velocities,

    Σ_Q mᵢ(Q)² mⱼ(Q)² ≤ C.

Write Wᵢ(t,x) for the weighted mass squared with center (t,x). Bound the sum by C L⁻⁴ ∫Wᵢ Wⱼ. Insert a Gaussian time cutoff increasing to one. Spatial Fourier expansion of the two densities contributes L⁶ |ŵ(Lv)|², four spectral factors at p, p+v, q, q−v, and a positive time delta approximation of

    φᵢ(p+v)−φᵢ(p)+φⱼ(q−v)−φⱼ(q).

Bound the product by half the sum of |aᵢ(p)aⱼ(q)|² and |aᵢ(p+v)aⱼ(q−v)|², retaining all support ball indicators. The two integrals agree by exchanging endpoints and reversing v. Along the central velocity difference the derivative is separated from zero on the convex support intersection. Integration there costs O(1) uniformly in the time cutoff. Integrate the decaying weight in the other two components of v at cost O(L⁻²). This cancels the outstanding L². Pass to the time limit by monotone convergence.

**Triple estimate.** Set A_Q = ∫_Q |u₁u₂u₃|. On Q bound each wave by a rapidly decaying convolution of its absolute data at t_Q evaluated along straight transport. Only arguments within O(L) of x_Q are used. On that region each envelope has L² norm and supremum of planar L² slice norms bounded by C mᵢ(Q). To see this, insert the square root weight in the data, absorb its inverse into polynomial decay of the convolution kernel and use Young's inequality in the plane and Cauchy–Schwarz in the normal coordinate.

Choose the normal perpendicular to the two velocity differences. Remove the common normal drift. At fixed normal coordinate the three transport maps from time and two planar coordinates to the plane have linearly independent kernel directions. Change coordinates to those directions. Ordinary Loomis–Whitney, equivalently iterated Cauchy–Schwarz for factors f(y,z)g(x,z)h(x,y), bounds the planar spacetime integral by the product of three planar L² norms with a fixed Jacobian. Integrate the remaining coordinate by Cauchy–Schwarz on two envelopes and the slice supremum on the third. Consequently

    A_Q ≤ C m₁(Q)m₂(Q)m₃(Q),        Σ_Q A_Q^(4/3) ≤ C.

The last inequality is Hölder on the three pair estimates with exponents 3,3,3. The same argument applies to the two fresh pumps and reflected test.

## The propagation between boxes

Use one internal half-wave at a time. Let n,m be test and source slab indices. For any one chosen spacetime point in each box, consider the matrix of kernel values from slab m to slab n, indexed by the spatial boxes. For n ≥ m+2 the retarded step is constant.

1. The largest entry is at most C/(1+|n−m|). On the compact frequency support use two coordinates perpendicular to the central internal spatial momentum. At fixed longitudinal frequency the transverse Hessian of the scaled phase divided by r is uniformly definite, with bounded higher derivatives. Two-dimensional stationary phase gives C/(r |t−s|), uniformly in the spatial linear term. Equivalently split at gradient size (r |t−s|)⁻¹ᐟ² and integrate by parts twice on dyadic outer annuli. Strong convexity bounds the inner area and the outer annulus areas by constants times squared gradient radii.
2. The spatial ℓ² operator norm is bounded by C. Factor the kernel through the common spatial Fourier variable with one smooth amplitude and one larger smooth cutoff equal to one on its support. Each factor is a sampling map from L² spectra into ℓ² on one slab or its adjoint. Evolve to that slab's middle by a unitary phase. The remaining propagator has a uniformly decaying envelope about a translation of length O(L). Each squared sample is bounded by a constant times a weighted spatial mass there. The spatial weights sum to a bounded function since the centers lie on a grid of spacing L with O(L) displacements. Any exponential time damping factors into contractions on the two separated slabs.
3. Interpolation gives an ℓ⁴ᐟ³ to ℓ⁴ norm at most C(1+|n−m|)⁻¹ᐟ². For adjacent or coincident slabs keep the retarded step. The kernel is bounded, and outside distance O(L) integration by parts gives rapid decay in spatial box distance. Row and column sums are bounded, giving the same estimate. Reverse ordered slabs outside the adjacent range contribute zero.

To pass from points to integrals, choose a point independently in each source and test box with probability density proportional to the absolute triplet product there. Multiply each box mass by the phase at its point. Average the matrix pairing. It is essential that the same sample in a given box be used against every other box. Taking the supremum entry by entry would lose the ℓ² bound.

Finally pair the sequences of spatial ℓ⁴ᐟ³ norms in the time indices against (1+|n−m|)⁻¹ᐟ². The discrete fractional integral maps ℓ⁴ᐟ³ to ℓ⁴. For a direct check, split the sum against f at distance H ≥ 1. Dyadic summation bounds the inside by C√H Mf and Hölder bounds the outside by C H⁻¹ᐟ⁴ ‖f‖₄ᐟ₃, with M the centered discrete maximal average. Take H = (‖f‖₄ᐟ₃/Mf)⁴ᐟ³ and use the ordinary maximal inequality on ℓ⁴ᐟ³. This proves the uniform scaled bound. Truncation to finitely many boxes and the same estimates on tails justify the retarded limit.

## Scope and adversarial checks

This proof avoids a global single-wave L² in time, L∞ in space estimate. It requires transverse triplets, a nonzero internal momentum and smooth remaining multipliers. It gives no bound on the nonlinear remainder. Removing a pump or making its support parallel can violate these hypotheses.

For a three-input source feeding a five-input response the same argument uses one transverse triple at each end and two extra supremum factors, costing r³ more. Near the [competing cone](EnergyBounds.md#where-does-a-competing-route-open), no tree has both poles. This observation alone does not make the corresponding coefficient observable at a large delay.
