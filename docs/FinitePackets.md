# Can two interactions receive the same gravitational radiation?

**Yes at a specified order of perturbation theory.** A single set of ten finite-energy incident wave packets gives two separated outgoing frequency bands. The first four packets produce the field that reaches both interactions. Each destination has three fresh pumps. The calculation derives both signed responses from the vacuum Einstein recursion, with a retarded propagator between the parent and each destination.

**This is a weak signal.** For a common small input amplitude λ, the parent term is proportional to λ⁴. Each child term is proportional to λ⁷ and decays like inverse distance along the chosen null path. No amplitude normalization, field copying or gain is inserted. These are coefficients of a formal expansion. We have no bound on the remainder of a finite-amplitude solution, no regenerative NAND and no estimate of pump depletion.

[Explore the two beams](../examples/radiation_lab.html) · [Run the SDK](../gravity_computer/radiation.py) · [Inspect the bounds](../results/packet_support.txt) · [Read the physical budget](#what-the-numbers-would-mean-in-a-laboratory)

## What the result says

Choose the ten signed central covectors and the polarizations below. Each positive-frequency incident field has a smooth compact spatial Fourier profile. Include its conjugate to make a real field. Put the parent at the origin. In coordinates (T,x,y,z) place the two groups of fresh packets at

    Xσ = (τ, σb, 0, −τ)       σ = −1 or +1.

Here b>0 is fixed and τ grows. The two group centers are simultaneous and spatially separated. The finite packets have tails and the devices are not isolated systems. In particular, the centers themselves are spacelike from the origin for b≠0. The leading signal uses the transverse extent of the parent front. No ray travels from the exact origin to either displaced center in time τ.

~~~text
                                            three fresh waves
                                                    ↘
  four parent waves  ──>  one radiation field  ──>  child −  ──>  band R−
                        along the −z direction   ↘
                                                    child +  ──>  band R+
                                                    ↗
                                            three fresh waves
~~~

Let Aσ(R,τ) be the coefficient of the product of the four parent labels and the three labels for child σ in the outgoing **plus** metric spectrum at a positive null covector R, expressed relative to Xσ. The labels keep track of powers of incident amplitudes. No labels are measured by a receiver. For sufficiently narrow positive bumps there is an open patch around each Rσ on which

    Aσ(R,τ) = i σ Cσ(R)/τ + O(τ⁻²),       Cσ(R)>0.

This statement assumes real incident coefficients at the marked centers. Each Cσ is smooth on the patch. The same field supplies both leading terms. Switching off one child's fresh input removes that mixed term and leaves the other child's coefficient unchanged. The spectral supports exclude contributions from any other signed count through degree seven in those patches, under the translation-invariant Fourier recursion with no extra free fields. This last statement is a support result and does not prove well-posedness of all repeated-label terms.

For the normalized family below and 0<ε≤10⁻⁸, the central coefficient satisfies

    64,000 ε^(7/2) < Cσ(Rσ) < 96,000 ε^(7/2).

This encloses the leading coefficient as τ tends to infinity at fixed ε. There is no certified threshold distance or uniform remainder as ε tends to zero. Measuring a pulse at a specified finite receiver is a separate problem.

## Matching the carrier without a converter

Use the covector convention exp(i k·X) and metric diag(−1,1,1,1). A positive covector travels along −k_space/k₀. In the [four-wave interaction](Resonance.md), a low leg has frequency (1+t²)/2 and the output has frequency 1−t². They agree exactly at t²=1/3. This leaves both high arms externally powered. In the parent frame put

    k₁ = (1, 1, 0, 0)                k₂ = (1, −1, 0, 0)
    k₃ = (−2/3, 0, 1/√3, 1/3)       k₄ = (−2/3, 0, −1/√3, 1/3)
    K = Σ kᵢ = (2/3, 0, 0, 2/3).

The low legs enter conjugated. In each local frame let n=k_space/k₀. Project the y axis onto the plane normal to n for a high leg, the x axis for a low leg or output. Normalize to e and put f=n×e. The real tensors P=ee−ff and X=ef+fe have zero temporal components and squared norm two. Use P on the highs, X on the lows. The [exact calculation](../experiments/resonance/equal_exact.py) over the rationals extended by √3 gives

    TT residual E(P,P,X,X) = −14 P
    TT residual E(P,P,P,X) = −13 X.

The coefficient of the resonant term growing linearly in T in the plane-wave particular solution is E/(2iK₀), hence +10.5i P for the first input pattern. These plane-wave coefficients are used inside an integral. They are not themselves output strains. Replacing one low input by X+δP gives relative cross error (13/14) conjugate(δ) at the center. Allowing all four inputs independent errors of radius δ gives worst first-order ratio (26/7)δ. The single-input contraction does not make a restoring gate. The [16 contraction rows](../results/equal_exact.txt) also agree with an independent lower-Riemann calculation.

### Aim two congruent crossings

Act on covectors. Rotate by −120° about x, then by σ45° about z. Apply a Lorentz transformation N fixing K. For q=T−z, c=−σ/8 and d=1/4 put

    h = c x + d y + (c²+d²) q/2
    N(T,x,y,z) = (T+h, x+cq, y+dq, z+h).

It preserves x²+y²−(T−z)(T+z), is continuously connected to the identity and has determinant one. It changes the directions and frequencies required of the fresh pumps. It is a specification of the beams and local frame, with no intervening physical boost of the incident radiation. Write Mσ for the three transformations in this order. Then

    Mσ k₃ = −K
    fresh covectors = Mσ k₁, Mσ k₂, Mσ k₄
    Rσ = Mσ K ≈ (0.85882228, −σ0.53324829, 0.65824829, −0.14117772).

Rest-frame geometry agrees exactly. The lab frequency of Rσ is different from the parent frequency. A larger network would need a separate resource and frame analysis. On the shared screen N adds only multiples of K to transverse vectors. The 45° roll sends parent P into −σ X in the child's slot 3. The parent's −14 P therefore contributes +14σ X there. Combining the two quartic residues gives **−196σ P** in the child output frame. The minus-frequency parent term is conjugated, including its phase.

The reason for the null rotation is visible when c=d=0. The sum of the fresh high pair then cancels the conjugated parent high pair exactly. A zero-frequency intermediate appears. Treating that case as a simple cascade would miss an additional pole.

## Separate the desired terms before propagating them

The ten signed centers are −k₁,…,−k₄ and the two fresh triples. The conjugate of each is also present. One target uses the first four and one triple, all with coefficient +1. Every other net signed count through degree seven is at least 0.04 away from the target in maximum component norm. The count includes repeated labels, since every integer vector with sum of absolute values at most seven is tested. The desired count already uses seven entries and admits no spare canceling pair.

For either target there are 118 proper subsets of its seven labels of size two through six after excluding the four parent labels together. Every one has absolute Minkowski squared norm greater than 0.08 at the centers. The excluded subset has sum −K. Thus **only the parent can propagate on shell as an internal intermediate** of this mixed coefficient. All incoming directions in the parent are distinct, as are those in each fresh triple.

The [support checker](../experiments/resonance/support.py) bounds radicals by integer square roots, then rounds the ten rows to a grid of 10⁻⁷ with one outward unit. It tests 433,905 integer vectors and both sets of subsets. Each incident lab spatial momentum is within Euclidean distance 10ε of its center. The signed null time component changes by at most the same amount. For ε≤10⁻⁸ the subset norm error is at most 4[2·14·7·10⁻⁷+(7·10⁻⁷)²] < 0.00008. The spectral and off-shell gaps stay open. This argument allows sufficiently small output neighborhoods and does not claim stability at arbitrary bandwidth.

## Deriving the retarded response

Use the unnormalized reconstruction integral over d³p, with no factors of 2π in the inverse plane-wave sum. Each incident packet uses time component sign(k₀)|p|. On the negative half use the conjugate coefficients. Translate a packet to Xσ by multiplying its spectrum by exp(−ik·Xσ). Tensors are spatial TT in the local frame and transformed covariantly to the lab. The spectrum and measure are specified in lab momenta.

### Why one pole is enough

Expand with commuting labels whose squares vanish. At a mask of total covector Q write E=−2 Ric + ∂C + (∂C)ᵀ for the residual with that mask's unknown metric set to zero. Here C is the lowered harmonic coordinate constraint. The missing linear term is −Q² times the unknown metric. The [symbol recursion](../experiments/resonance/quartic.py) computes inverse metrics, connections and Ricci by ordered disjoint partitions. For a retarded solution the inverse is

    G(Q) = 1 / (|Q_space|² − (Q₀−i0)²).

Away from the null cone this is ordinary division. Disjoint partitions preclude two factors of the same parent propagator in one tree. All other intermediate denominators are separated from zero. The full seventh-order source is therefore affine in this one distribution. Its pole coefficient is the child quartic kernel with the **entire parent residual tensor** as the third input. To see this, collapse the four parent labels into one leaf in every tree containing their full inverse. Expanding that leaf recovers precisely the original ordered partitions. The regular part retains all trees missing that inverse. No adjustable coefficients are involved.

For clarity on the constraints, strip i from the lower gauge source c and write L(Q,H)ⱼ=QⁱHᵢⱼ−Qⱼ tr(H)/2. At a new degree, the contracted Bianchi identity and zero lower Ricci give L(Q,Ric_lower)=0. Hence L(Q,E)=−Q²c. Since Q²G=1, the solved field has L(Q,H)=−c. The harmonic constraint cancels and so does Ricci. Products involving the parent pole are distributions in the independent leaf variables. The four-parent and three-fresh sum maps each have rank four because two distinct null cone normals suffice. This gives smooth compact pushforwards by integration in local coordinates. In particular the parent pole and the total shell can be used as independent coordinates before restriction. No product of coincident singular denominators is required.

### Why the TT product gives the residue

On the parent cone L(Q,E)=0. A tensor satisfying this condition at nonzero null Q is spatial TT modulo terms Q⊗v+v⊗Q. Eliminate the temporal row using Q₀≠0, then use the constraint to get trace and divergence zero. The child TT symbol annihilates a pure gauge input. One proof starts with the other three waves in harmonic coordinates, solved through their nonresonant orders. Pull back this solution by the infinitesimal displacement generated by V with the fourth, square-zero label. Start V with the desired null plane wave. To keep the pulled-back coordinates harmonic, solve the scalar wave equation on that metric for each component of V through subsets of one and two of the other waves. Each required denominator is nonzero. Ricci remains zero by covariance. Uniqueness of the lower harmonic solutions identifies all proper coefficients with the recursion. At the final mask the unconstrained gauge term is a gradient with zero TT projection, and the top metric enters the reduced equation multiplied by the vanishing total square. Thus the pure gauge input has zero TT output. This also justifies working in the rotated screens.

### Delay and causality

Let P denote the signed parent subtotal near −K, R the final positive null covector. Writing the answer in the child-centered phase convention gives exp(iP·Xσ). At fixed spatial Fourier momentum the forced wave equation is the oscillator H″+ω²H=E. Its positive outgoing coefficient is the source integrated against exp(−iωT)/(2iω), giving −πi/R₀ on the total shell. After integrating the leaf variables at fixed P and R the response is

    Aσ = (−πi/R₀) ∫ d⁴P exp(iP·Xσ) [B(P,R)+G(P)F(P,R)].

Here F and B are smooth compact densities, including the spectral factors and the projected tensors. The absolute size of the regular part can be large. At large τ it decays faster than every power by integration by parts in P₀.

Put p=−P_space, ρ=|p| and l=P₀+ρ. The singular factor near the negative parent shell is (l−i0)⁻¹/(2ρ) up to smooth terms. Its Fourier integral for positive τ gives +πi/ρ times the on-shell density. To verify the error estimate, subtract the density at l=0 times a smooth cutoff equal to one near zero. The remainder divided by l is smooth. The cutoff pole differs from the full pole by a smooth tail whose derivatives of positive order are integrable. Reversing the delay eliminates the pole contribution to all algebraic orders.

The remaining phase is exp[−iτ(ρ−p_z)−iσbp_x]. At fixed p_z>0 change radial variable to s=ρ−p_z. The transverse area is ρ ds dθ, canceling 1/ρ. The angular average is smooth at s=0 by Taylor expansion and angular symmetry. Two integrations by parts give

    Aσ(R,τ) = −2π³i/(τ R₀) ∫ F(−z,0,0,−z; R) dz + O(τ⁻²).

Here z is positive. Smoothness and compact support make the bounds uniform on a small output patch for fixed b and ε. The leading term is independent of the fixed transverse displacement. A displacement growing proportionally to τ would change this calculation. The stationary integrand is real with sign −σ. Nonnegative bump spectra nonzero near the central configuration give an open set of contributing points by the rank condition. This proves the two nonzero asymptotics. It supplies neither a finite-distance error constant nor a causal analysis of a self-gravitating finite apparatus.

## A quantitative coefficient with finite inputs

Use ε as a lab spatial spectral width and xᵢ as the three-component signed offset divided by ε. Each input coefficient is

    π^(−3/4) ε^(−3/2) exp(−|xᵢ|²/2) χ(|xᵢ|).

Take a smooth cutoff between zero and one equal to one through radius 9 and zero from radius 10. The [numerical implementation](../experiments/resonance/packet.py) specifies the transition. This family has finite linear wave energy and nearly unit spectral squared norm per incident half. It is localized in frequency and rapidly decreasing in position. It is not compact in position.

For R=Rσ the stationary integral is the product measure on the seven momenta with seven delta constraints. Three constrain (Pₓ,Pᵧ,P₀−P_z) to zero, four constrain the total to R. Integrating the free parent longitudinal variable introduces no extra factor. Use the signed spatial variables. Rescaling gives ε²¹ from the measures, ε⁻⁷ from the constraints and ε^(−21/2) from the profiles. The net power is **ε^(7/2)**.

Write the scaled constraints as D x + N(x). For each leg the derivative of the time component is k_space/k₀. The [integer enclosure](../results/packet_support.txt) uses positive elimination pivots on D Dᵀ−I and bounds det(D Dᵀ) between 28281 and 28282. The smallest singular value exceeds one. The following estimates justify a finite-width enclosure without sampling a 14-dimensional surface.

1. Decompose x=y+q orthogonally along ker D and its normal space. All supported x have norm at most 10√7<27. On |x|<28 the time-component Hessians in unscaled coordinates have norm below 2. Summing the two time rows gives |N|≤2ε|x|² and ‖N′‖≤4ε|x|.
2. For |y|≤27 use q=−D_normal⁻¹ N(y+q). It maps the ball |q|≤0.00002 into itself and contracts by at most 0.0000012. Every supported solution is in this ball. Integration of the deltas in q gives the reciprocal absolute determinant of the normal derivative. Relative to the linear answer the determinant is between (1±0.0000012)⁷. The Gaussian contributes the extra exp(−|q|²/2). Together the reciprocal determinant correction and Gaussian lie between 0.99999 and 1.00001.
3. For |y|≤8 every cutoff is one. The excluded 14-dimensional standard Gaussian mass is exp(−32) times the sum of 32ʲ/j! from j=0 through 6, below 10⁻⁷. The full Gaussian integral bounds the upper side.
4. On the stationary ray, transformation to the child's frame leaves the inherited covector on its central line, within 4·10ε per component. The three fresh legs have the same bound from the inverse frame matrix's maximum absolute row sum below four. The interval recursion encloses the projected signed numerator between 159 and 233 in magnitude throughout these boxes, with sign −σ. It uses the screen quotient only on the stationary fiber.

Multiplying the bounds by 256π^(19/4)/(R₀√det(D Dᵀ)) proves the stated 64,000 to 96,000 enclosure. The continuous argument and derivative estimates are analytic. The finite algebra enclosures use directed integer arithmetic. The [Lean checks](../formal/Radiation.lean) cover the elementary identities, separately from the analytic and interval arguments.

### Independent tests and limitations

The [seven-input SDK](../gravity_computer/radiation.py) retains all 127 nonempty masks. At the centers the regular source plus component is about ±16,549 and the cross component about 29,808. The coefficient of the parent inverse is ∓196 plus and zero cross. Discarding regular terms at finite delay would be unjustified. Detuning the first frequency by factors from 1+10⁻⁴ to 1+10⁻⁷ reduces the relative tensor residue error from about 0.037 to 0.000037.

In [sampled results](../results/packet.txt) a Gaussian quadrature by scrambled Sobol points and Newton correction of the seven normal coordinates gives |Cσ|/ε^(7/2) ≈ 79,855.85 at ε=10⁻⁸. The full seven-input and factored four-input symbols agree to within 10⁻⁸ at the checked points. These implementations share the tensor operations. A separate first-kind connection and lower-Riemann method checks the central four-input table. The forward and reversed delay check uses Gaussian and exponential test functions for the singular integrals. No finite-time evolution of the full metric is represented by that check.

## Can the child restore its incident level?

**The selected four-input radiative channel is too weak throughout this narrow family.** Consider the selected signed channel of one child with the three specified fresh packets. Hold their local polarizations fixed at plus, plus and cross. Allow any two-polarization free incident spectrum in the ball of radius 40ε around −K. This includes the parent radiation band. Measure the Euclidean norm of the two spectral components in L² of lab spatial momentum. The child quartic map T is conjugate linear in the positive input, and

    ‖T‖ < 10¹⁵ ε^(7/2) ≤ 10⁻¹³

for unit fresh profiles and 0<ε≤10⁻⁸. Independent scalar multipliers on the three pumps multiply this bound by the absolute product of their magnitudes. The bound uses no separation limit. It applies to the four-input free scattering term, not to all seven-input diagrams or an arbitrary finite-amplitude solution.

To derive it, fix the input and output momenta and integrate the fresh spectra against four conservation deltas. Eliminate the three components of fresh leg 2 by spatial momentum. Differentiate the remaining total time component with respect to the x momentum of fresh leg 1. The Jacobian is n₁ₓ−n₂ₓ, strictly greater than one on both beam supports by the interval check. The intersection of the two supporting balls along that line is an interval, so there is at most one root. The other five variables occupy volume at most (20ε)⁵.

Over this entire support the [interval test](../experiments/resonance/support.py) bounds every entry of the two-by-two plus/cross source matrix in magnitude by 20, hence its operator norm by 40. The varying link direction is allowed. The link support after transforming to the child frame has component radius at most 160ε. A change of TT screen preserves the polarization norm modulo gauge. The output time component exceeds 0.8 and the three scalar spectra together are bounded by ε^(−9/2). Thus the kernel norm is below 4 × 40 × 20⁵ ε^(1/2). The output support has radius at most 70ε. Cauchy–Schwarz in the input and integration in the output multiply this kernel bound by at most (80 × 140)^(3/2) ε³. This proves the claim. The bounded kernel on bounded sets also defines a compact map.

This large safety margin shows why nonzero delivery does not solve restoration. Concentrating a fixed spectral norm into a narrower frequency and angle range spreads energy over a larger region of spacetime. Stronger or broader pumps and different geometries fall outside the bound.

## What the numbers would mean in a laboratory

In the free regions use a length unit L=c/(2π·900 Hz)≈53.0 km, giving parent high and low frequencies 900 and 600 Hz. The child outputs are near 773 Hz on the lab clock. For ε=10⁻⁸ the characteristic incident spatial scale L/ε is 5.30 × 10¹² m and the temporal scale is about 4.91 hours. The phase variation across an angular spread of order ε becomes large at distances of order L/ε², about 5.30 × 10²⁰ m. This is a diffraction scale, not a certified working separation. A small signal delay changes the 773 Hz phase by 0.04 rad in about 8.2 µs.

For real free waves with the stated Fourier convention the leading weak-wave energy per isolated beam is

    π² c⁴ L/G × ∫ |k|² |a(k)|² d³k.

This follows from the time-averaged TT energy density c⁴〈∂₀hᵢⱼ ∂₀hᵢⱼ〉/(32πG), two conjugate halves, polarization norm squared two and Parseval. Physical screen norm is unchanged by a Lorentz change modulo gauge. Neglecting width corrections, a common multiplier λ=10⁻¹⁰ gives a parent peak strain component of order 1.33 × 10⁻²¹ and total incident energy about 4.97 × 10³⁰ J across ten beams. This is an illustrative normalization, not a required threshold. No source efficiency is assumed.

At large τ, each selected output's squared norm on a fixed small patch scales as λ¹⁴/τ² for fixed ε. Its leading center coefficient additionally contains ε^(7/2). Neither the central value nor the integral over a patch measures the full energy exchange. We have two weak mixed outputs, not two independently powered copies. A physical design would need a finite-distance bound, a complete nonlinear evolution with constraints and pump backreaction, a history channel, and controlled access to the receivers without collapse.

## Fixed energy and arbitrary pulse shapes

The [energy estimate](EnergyBounds.md) controls the full seven-label term at every delay and a separate free-link term with arbitrary spectral profiles. It gives necessary pump budgets for simultaneous transmission. The inverse-distance law holds at fixed width and does not describe the entire range of separations as bandwidth shrinks.

## Reproduce

~~~sh
python3 -m pip install '.[transport]'
python3 experiments/resonance/equal_exact.py
python3 experiments/resonance/support.py
python3 experiments/resonance/packet.py
python3 -m unittest discover -s tests -p test_radiation.py
lean formal/Radiation.lean
~~~
