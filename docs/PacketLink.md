# How much of a gravitational wave can a child receive?

Follow the crest of a wave to the center of a detector. The crest arrives on time, yet parts of the beam travel at a slight angle. They spread sideways and acquire different phases. A detector of finite size can miss them. It can also pick up another beam crossing the same plane.

We can quantify all three effects for a specified packet in linearized vacuum gravity. In this example two children each see a signal within the required amplitude band. Each would have to observe a disk **3.79 million kilometres in radius** for 28.29 seconds, resolve the wave coherently and couple it into a nonlinear interaction. We can calculate the observation. The physical coupling remains open.

[Try the receiver](../examples/window.html) · [Packet measurements in the model](../results/packet_link.txt) · [Reproduce](Reproduction.md)

## The signal and the question

In the [six-mode interaction](Exchange.md) a data wave D and three pumps S, H₁ and H₂ share energy with two outgoing waves R₁ and R₂. For each i, S + Hᵢ = D + Rᵢ in four-momentum. Both outputs have the same central frequency as D. The [fixed-shift model](Detuning.md) gives a conditional guarantee. Start with |D| between 0.646 and 0.714. The magnitudes of R₁ and R₂ then lie within 0.68 ± 0.027298 at the chosen interaction time.

Orient each child so that its own D points along the corresponding outgoing wave. Rotate the rest of that child's apparatus by the same rotation. For circular polarization the coefficient in the child's frame gains a factor exp(2iγ), where γ is the roll about the ray. The [carrier calculation](Handoff.md) uses tan(γ/2) equal to 3 and 1. We keep these orientations. The question is whether a receiver looking for the original pulse shape still sees the required complex signal.

~~~text
parent exit              free propagation             child entrance
R₁ in parent     ───────────────────────────→   disk 1, test against D₁
R₂ in parent     ───────────────────────────→   disk 2, test against D₂
                                                   ↓
                                        compare with the input band
~~~

The parent supplies the two complex numbers from the nonlinear model. We prescribe the same packet shape on each number. This is the key physical assumption. The finite-packet calculation neither derives that shape from the pump interaction nor inserts a physical filter into spacetime.

## Specify an exact free field

Use local z along a beam, k = 2πν/c, ν = 900 Hz, b = 0.0007 and d = 0.0002. Let q range over a unit disk, r = |q|, and −1 ≤ s ≤ 1. Define

    v = 1 + d s,        a = √(v² − b²r²)
    frequency = ν v,    spatial wave vector = k (b q₁, b q₂, a).

Every component travels on the light cone. Its normalized four-vector lies within 0.0008 of the central one since v−a = b²r²/(v+a). Thus the chosen packet fits the three-cell momentum exclusion test. This test leaves the strengths of the intended interactions undetermined.

Choose real spectral amplitudes

    A(r) = √(11/π) (1−r²)⁵,       B(s) = cos(πs/2)

and zero outside these sets. Both have unit squared integral with measures d²q and ds. Use the unitary inverse Fourier transform horizontally and the opposite sign in time. Set X = kb x_perp and τ = 2πν d (t−L/c) on the plane at distance L. The carrier factor is exp(−iτ/d). The remaining propagation factor is

    exp(iφ),        φ = kL(a−v) = −kL b²r²/(v+a).

For each direction rotate the central orthogonal basis e,f to the new screen by the shortest rotation of the ray. The tensor H = (e+if)⊗(e+if)/2 has unit Frobenius norm, zero trace and zero contraction with the wave vector. Each component solves the linear vacuum equations. This construction has finite energy and tails in both space and time. It does not have a finite emission front.

Project H onto the central circular tensor. Resolving the rotation in its plane gives a vector overlap (1+a/v)/2. Squaring gives P = [(1+a/v)/2]². For the conjugate tensor the overlap magnitude is [(1−a/v)/2]² < 10⁻¹². The two frequency signs are included in the real metric. The central roll factor applies to the projection of the whole beam because the envelope is rotationally symmetric.

## A window on the field

Let u be the inverse transform of AB with the central carrier included. The child integrates the field contracted with the conjugate of its central polarization and with the conjugate of u, only for |X| ≤ R = 50 and |τ| ≤ T = 16. There is no renormalization for missing area. Write W for this window and w for the inverse transform with multiplier P exp(iφ). Removing the known frame rotation, the desired coefficient is M = ⟨Wu,w⟩.

The two envelope factors of u are

    U(X) = √(11/π) 3840 J₆(|X|) / |X|⁶,
    V(τ) = π cos(τ) / [√(2π) (π²/4−τ²)].

The first follows from five integrations by parts in the radial Bessel transform using (xⁿ Jₙ)′ = xⁿ Jₙ₋₁. The second follows by splitting the cosine into exponentials. Use the continuous limits at the apparent singularities. With |J₆| ≤ 1 from its angular integral, the two squared tails obey

    pₓ ≤ 22 × 3840² / (10 R¹⁰),
    pₜ ≤ π / [3 T³ (1−π²/(4T²))²].

Integrate in polar coordinates for the first and bound the two temporal tails by a multiple of τ⁻⁴ for the second. Thus p = ‖(1−W)u‖² ≤ pₓ + pₜ < 0.0162².

Take L = 3 × 10¹⁰ m. Now |φ| ≤ 0.139 r². With y = r² the radial probability density is 11(1−y)¹⁰, so the average of y² is 1/78. Using 1−cos φ ≤ φ²/2 and 1−P < 10⁻⁶ gives

    1 − Re ⟨u,w⟩ ≤ ℓ = 10⁻⁶ + 0.139²/156.
    ‖w−u‖ ≤ √(2ℓ) < 0.0159.

For the second line use ‖w‖ ≤ 1. In the omitted region write w = u + (w−u). This saves nearly an order of magnitude over treating the entire missed field as unknown. The result is

    Re M ≥ 1 − ℓ − p − √p ‖w−u‖ > 0.9993,      |M| ≤ 1.

## What if every other beam is present?

Take one packet per direction in the [16-direction layout](Handoff.md), with arbitrary translations and phases. Bound the sum of squared incident coefficients by 198, counting a transferred mode only once. This is an explicit norm budget for the superposition. The three sets of pumps and one input require less than 198 units in the conditional model. No claim is made for unlimited background radiation or uncatalogued modes.

For either receiver normal n and any other central direction m the absolute dot product lies between 7/25 and 423/425. Its projected transverse momentum is at least 0.096 in carrier units, far from the test disk even after the 0.0008 perturbation. The two spatial spectra are disjoint at every time, for either frequency sign. Integrating over an infinite plane therefore gives zero even for a finite time window. Only the omitted spatial tail can leak.

At fixed frequency the area Jacobian from a beam's own transverse coordinates to the receiving plane in momentum space is |n·k̂|/|m·k̂|, by projecting a patch of the frequency sphere onto both planes. The direction k̂ differs from m by less than 0.000701. Thus the Jacobian exceeds Jₘ = |n·m|−0.000701. Its sign before taking absolute values is constant across each cap, so the map is one-to-one there. Changing variables and using Parseval bounds the norm on the tilted plane by 1/√Jₘ for a unit packet.

The [exact direction sum](../experiments/resonance/packet_link.py) gives Σ 1/Jₘ < 37.32 for each receiver. Cauchy–Schwarz over the 15 coefficients bounds the contaminating amplitude per frequency sign by √(198 pₓ × 37.32) < 0.00157. Count both signs and add the tiny self-conjugate term. The resulting error is below 0.0032. For either child we obtain

    0.652702 × 0.9993 − 0.0032 ≤ |D_child| ≤ 0.707298 + 0.0032.

**Both magnitudes lie in [0.649, 0.711].** The inequalities hold over the entire input band under the stated assumptions. A detector measuring the wrong polarization or feeding a different spatial mode to a pump need not achieve them.

## Ways to lose the signal

Lengthen the free flight to 10¹³ m while keeping the receiver fixed. At fixed s the full overlap is an oscillatory integral in y. Its weight 11(1−y)¹⁰P decreases to zero and the phase derivative has increasing magnitude kLb²/(2a). Integrate by parts once. The endpoint and the integral of the absolute derivative of the weight divided by |φ′| together cost at most 22(1+d)/(kLb²/2) < 0.477. The finite window adds at most 0.0162 by Cauchy–Schwarz. Even including the other beams, the child magnitude is below 0.353. A refocused receiver would be a different experiment.

| Setting | Computed magnitude of M | Interpretation |
|---|---:|---|
| Nominal | 0.999820 | Little shape loss |
| Long flight | 0.233596 | Different directions lose phase coherence |
| Radius reduced to 3 | 0.505118 | Too little illuminated area sampled |
| Half duration reduced to 2 | 0.816278 | Pulse cut short |
| Clock late by 100 µs | 0.999820 | Extra phase about −0.56549 rad |

Two quadratures compute M. One transforms the template on the receiving plane. The other integrates a pair of Bessel functions analytically over the disk and uses the sinc kernel of the time window. At 96 nodes per variable they agree within 10⁻¹¹. With nominal seed 0.68 and only the intended projections, the simulated child inputs have magnitudes 0.678880 and 0.679592. Their four output magnitudes range from 0.678545 to 0.679625 in the conditional Hamiltonian. This calculation assumes the measured projection is the pump input. No phase correction follows from it.

## Size, energy and causality

The radius R/(kb) is 3.787 × 10⁹ m. The half duration T/(2πνd) is 14.147 s and flight time is 100.069 s. The two centers are 1.64639 L apart. Even subtracting both radii, their distance exceeds light travel over the entire observation interval. The windows are spacelike separated. A device collecting the whole disk at its center must wait at least until roughly 126.848 s after the nominal exit, including light travel from the rim. The mathematical projection is a distributed observation.

To put a scale on the field, let the real metric perturbation be h₀ z times the unit tensor packet plus its conjugate. The weak transverse-traceless wave energy flux has coefficient c³/(32πG) multiplying the squared time derivative, with axial factor a/v. Parseval gives the energy crossing the entire plane,

    E = c³ h₀² |z|² (2πν) ⟨v a⟩ / [16πG (kb)² d].

The two frequency signs give the factor two. The average uses |AB|² and lies between 0.999 and 1.001. At the illustrative scale h₀ = 10⁻²¹ the coefficient is 1.303 × 10¹⁵ J per squared mode amplitude. A budget of 198 units corresponds to about 2.58 × 10¹⁷ J. This chosen normalization is neither a peak strain nor the strength needed for nonlinear operation. It cannot be used to claim a pump efficiency or to exclude collapse.

In [weak transport](Shape.md), Gaussian pumps select a line integral and emit another field. To compare that response with Wu we still need a common incident spectrum, flight and timing model for the two experiments.
