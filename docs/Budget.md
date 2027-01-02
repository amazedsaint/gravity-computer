# Can two loaded receivers draw enough power?

A child gate brings its own pumps. When they meet the wave from the parent they can feed energy into that very wave. Giving a child a copy of a finished waveform would miss this effect. Here the parent and both children share two fields throughout the evolution.

**There is a range in which even sustained overlap cannot produce a reusable output.** In a model of sixteen traveling waves, the two links each carry less than 2% of the incident amplitude norm. The four child outputs each carry less than 0.04%. These bounds hold at every time for the small incident fields defined below. They allow pump depletion, real phase shifts and exchange between the outputs. They concern straight rays and a fixed list of interactions.

[Load both receivers](../examples/budget.html) · [Exact geometry and numerical comparisons](../results/budget.txt) · [Reproduce](Reproduction.md)

## Count each field once

Every cell has the following directions, given as numerators over 85. Take one common carrier frequency and positive helicity.

| Role | S | D | H₁ | R₁ | H₂ | R₂ |
|---|---|---|---|---|---|---|
| Direction | 51,68,0 | 51,0,68 | −51,0,68 | −51,68,0 | 45,−72,−4 | 45,−4,−72 |
| Field | shared pump | data | pump | output | pump | output |

~~~text
                     data D + three pumps
                            parent
                       ╱             ╲
            R₁ = left D             R₂ = right D
          + three pumps              + three pumps
               ╱    ╲                   ╱    ╲
             11      12               21      22
~~~

Rotate each child to point its D direction along its link. In the [screen convention](Handoff.md), choose rolls γ with tan(γ/2) equal to −1 and −5/3. A second layout uses 3 and 1. Each child adds five directions. The sixteen fields start with ten occupied slots, nine pumps and the original D. There are no initial fields on the two links or four terminals.

Use position in units of W and time in units of W/c. For complex metric coefficients z with the real field obtained by adding the conjugate, take

    (∂τ + nⱼ·∇) zⱼ = i δⱼ zⱼ + i (kW/2) ∂H/∂conj(zⱼ)
    H = 2 Re Σ V zₐ z_b conj(z_c z_d),       k = 2πν/c.

Each cell contributes three quartets. The two desired ones have (a,b,c,d)=(S,Hᵢ,D,Rᵢ) and exchange uses (H₁,R₂,H₂,R₁). The [local Einstein contraction](Exchange.md) gives moduli 4913/1800, 4913/1800 and 297754/65025. The transport factor follows by differentiating the carrier in the [wave operator](Shape.md). Use the exact complex coefficients in the [SDK](../gravity_computer/exchange.py). The child D coefficient in the local screen is exp(2iγ) times the shared field, so the first two V in that cell acquire exp(−2iγ) in shared coordinates. This also gives the reverse interaction when differentiating H.

The resonance test finds no additional nonforward central triples in either layout. The Hamiltonian keeps those nine quartets. Differentiating squared magnitudes shows equal signed action currents within each quartet, opposite on the incoming and outgoing pairs. Integration in space conserves the sum of the sixteen squared norms. Real diagonal rates δ do not contribute to these currents. This does not derive the shifts, the neglect of other polarizations, the fixed directions or a global spacetime. The bound is an a priori estimate for regular solutions of this system.

### What fraction of the increase belongs to the child?

Let D₀ be the original data action. Call the actions of the data field, the two links together and all four terminals D, L and T. These are integrated squared norms. In a desired parent interaction D and L change by equal amounts. In a desired child interaction L and T change by equal amounts. Exchange preserves each group total. Thus

    D − L + T = D₀.

Compare two trials with the same input. When the child pumps are off, T vanishes. Turning them on gives ΔL = T + ΔD. Only the residual ΔD describes a change in the action gained by the original data field. Measuring L alone would confound two sources of energy.

## A bound for a whole crossing

A long thin pulse can have a large peak at modest total energy. Control the amount that can sit on one line through it as well. For a profile F define X(F) to be the supremum of its L² norms on every translate of the following subspaces.

* A point, giving the supremum of the magnitude.
* Each line parallel to a difference of two directions in a retained quartet.
* Selected planes spanned by two of these lines, specified below.
* All of space, giving the ordinary amplitude norm.

For mode i label its rays by y=x−nᵢτ. Let Fᵢ(y) be the supremum of its magnitude along that ray from the start to a finite time T. A real diagonal phase can be integrated away on each ray. Each contribution to Fᵢ is then bounded by kW|V|/2 times

    J(y) = ∫ F₁(y+a t) F₂(y+b t) F₃(y+c t) dt,

where a,b,c are differences between the output velocity and the three other velocities. Extend the positive integral over the real line. Permute the factors freely. All relative speeds in a quartet are at least √(32/25).

**Slice estimate.** We show X(J) ≤ A X(F₁) X(F₂) X(F₃). For each y apply Cauchy–Schwarz in t. The first squared integral costs at most X(F₁)²/|a|. To bound the remaining integral of F₂² F₃² over y and t there are three cases.

1. At a point use the line bound for F₂ and the point bound for F₃.
2. On a line or plane P with b transverse, change variables to y+b t. Its volume factor is the length of the perpendicular component of b. Use the next higher slice for F₂ and the point bound for F₃. We need the new slice in our list and |a|² |proj⊥ b|² ≥ A⁻⁴.
3. In space, or on a plane tangent to all three velocities a,b,c, translate y by c t inside the same slice. Integrate F₂² along the line b−c, at cost X(F₂)²/|b−c|. Integrate F₃² over the original slice. In full space this gives the stronger bound ‖J‖₂ ≤ X(F₁) X(F₂) ‖F₃‖₂.

Reduce integer direction differences to primitive lines up to sign. Cross each pair to get candidate plane normals. Keep a plane if every choice of output and quartet is tangent or has a permutation satisfying the transverse inequality. Then test every line against every such choice, requiring a successful rise into a retained plane. For normal u the squared projection is (u·b)²/|u|². For line direction u use |u×b|²/|u|². The [integer checks](../experiments/budget.py) use a common denominator throughout.

| Roll tangents | Lines | Candidate planes | Retained | A | Sufficient strength |
|---|---:|---:|---:|---:|---:|
| −1, −5/3 | 30 | 348 | 326 | 5/2 | 1/280 |
| 3, 1 | 30 | 343 | 340 | 16 | 1/1792 |

A better constant extends a proof. It need not improve energy transfer.

## Close the estimate with both children attached

Let M bound all entrance X norms. Define μ=kW M²/2 and let x be the maximum X(Fᵢ) divided by M, taking M positive. A link participates in two desired child terms, one desired parent term and one exchange term. Their coefficient moduli sum to less than 3+3+3+5=14. All other rows cost less. Thus

    x ≤ 1 + 14 A μ x³.

If 14 A μ ≤ 1/8, x cannot first reach 4/3, since the right side there is at most 35/27. The continuity argument matters because the cubic inequality alone also permits large x. Work on finite regular intervals with locally bounded slice norms. An extension by h adds at most 7 kW h times the cube of the maximum envelope norm over the extended interval, by translation on every slice at fixed time with the other two factors bounded pointwise. This gives continuity. No estimate on derivatives of a gravitational metric is implied.

Use m for the initial D norm in space. Let d, b, f be the largest **ordinary spatial L² norms of the ray suprema** in the data, link and terminal groups. In every product feeding one of these fields the other two factors are pumps. Apply case 3, using X ≤ 4M/3 on the pumps. With u=3μ(4/3)² and v=5μ(4/3)²,

    d ≤ m + 2u b
    b ≤ u d + v b + 2u f
    f ≤ u b + v f.

The last term in the middle line is the child load. Eliminating d and f gives

    b ≤ u m / [1−v−2u²−2u²/(1−v)],     f ≤ u b/(1−v).

The denominator is positive throughout each stated range. At μ=1/280 these ceilings are 12810/650183 and 252/650183 times m. If m vanishes both bounds vanish. These inequalities also bound the overlap with any unit receiving mode. A nominal level requiring 95% of the incident norm on each output cannot be reproduced. Different signal codes with shrinking levels require their own noise analysis.

## What does this mean at fixed energy?

A sufficient entrance condition is angular wavevector support in a ball of radius π/W about each carrier. In scaled units, apply the unitary Fourier transform along a slice. Cauchy–Schwarz on the remaining r normal frequencies costs at most √[volume of the r-ball of radius π / (2π)ʳ]. The factors for r=1,2,3 are 1, √(π/4), √(π/6). Thus X is bounded by the ordinary spatial norm. This support condition applies only at entry.

For the weak-wave energy convention E=c⁴ k² W³ ‖z‖²/(16πG), an energy ceiling E per incident slot gives μ=8πGE/(c⁴ k W²). At 900 Hz, W=10⁹ m and 4.77 × 10¹⁸ J per occupied slot, each terminal norm ratio is at most about 7.84 × 10⁻⁷⁴. The ten beams cost up to 4.77 × 10¹⁹ J. In this idealization the ceiling holds for every phase and pulse shape inside the entrance ball. Exceeding the threshold has no positive implication.

## Check the prediction by two independent calculations

Use round Gaussian envelopes exp(−|x|²/2) of equal peak h. They have X=π^(3/4)|h| by direct integration, with no spectral cutoff. Set β=kW|h|²/2=0.0005. Now μ=π^(3/2)β. Pumps meet the signal at time zero and meet the links three time units later at the corresponding positions. Evolve from −2 to 5.

* In the [three-dimensional simulation](../gravity_computer/budget.py), stream all fields by Fourier translation on a periodic cube, take a local fourth-order Runge–Kutta interaction step and stream another half step. Check the sum of all sixteen actions. At side 16 and 40 sites per axis with 28 steps, link norms are 0.00084695 and 0.00084588. Terminal norms range from 7.91 × 10⁻⁷ to 9.02 × 10⁻⁷. Doubling the time resolution at 32 sites and increasing side and mesh together test different errors. The periodic simulation is a diagnostic. The proof uses unbounded space.
* Independently, integrate the first nonzero child term over ordered times −2≤t₁≤t₂≤5 in free space. Along a final ray at child-relative position y the five envelopes have arguments y+sⱼ. For the two fresh pumps the shifts are (R_child−nⱼ)(t₂−3). For the three parent inputs use (R_child−R_link)(t₂−3)+(R_link−nⱼ)t₁. If m is their mean shift, completing the square leaves weight exp(−Σ|sⱼ−m|²/2). The spatial inner product between samples with means m and m′ divided by the initial squared norm is 5^(−3/2) exp(−5|m−m′|²/4), times both weights. Gauss quadrature at 24 and 32 nodes per time gives all four leading norms within 0.2% of the fine coupled values. Higher interactions are omitted from this second calculation.

Removing the seed gives six dark outputs. Changing the rolls redistributes the four outputs. A prescribed data phase rate of two reduces both links. At β=0.03, outside the proof, the first link norm rises from 0.052615 to 0.052823 when the child pumps are enabled. Deleting exchange gives 0.050965. In the loaded and unloaded 56-step runs, the total link action increases by about 3.852 × 10⁻⁵. The four terminals together carry 3.852 × 10⁻⁵. Using the displayed norms, the residual is below 3 × 10⁻¹¹. The extra power seen in the links is almost entirely accounted for by the child interaction. These are stress tests of a model. At the illustrative kW≈18,863 even β=0.0005 would imply a formal weak-wave compactness √π kW β/4 above four. Those simulation amplitudes have no demonstrated weak-gravity realization.

A physical test still needs finite sources, diffraction, omitted scattering, pump stress and causal access in a common spacetime. The argument controls a specified envelope system. It cannot certify the geometry that would have to support it.

A [wave equation with local cubic sources](Diffraction.md) lets the incident packets spread. Comparing two inputs there gives a bound even when the terminals already contain a field.
