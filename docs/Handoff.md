# Can two children use the parent's outgoing waves?

Imagine watching a wave leave a source. Move with its crest to the child. Two things have to agree when you get there. The child must accept a wave moving in exactly that direction. Its definition of a positive stretch must also agree with the pattern of stretch you brought along.

We can meet both conditions at the centers of two beams by turning the entire receiving arrangements. The construction uses one frequency throughout. A finite wave has a spread of directions, and the price of controlling that spread is a large illuminated area. This sets a concrete test for any proposal to replace the central rays with beams.

[Explore phase and aperture](../examples/handoff.html) · [Exact checks and trajectories](../results/handoff.txt) · [Reproduce](Reproduction.md)

## The source of each signal

Use a data field D and three energy supplies S, H₁, H₂. Start two receiving modes R₁ and R₂ empty. At unit frequency the wavevectors have spatial parts given by these rows divided by 85.

| Mode | S | D | H₁ | R₁ | H₂ | R₂ |
|---|---|---|---|---|---|---|
| Direction numerator | 51,68,0 | 51,0,68 | −51,0,68 | −51,68,0 | 45,−72,−4 | 45,−4,−72 |

All directions have unit length. Adding the vectors shows that S + Hᵢ = D + Rᵢ. The cubic product S Hᵢ conj(D) therefore oscillates at the frequency and momentum of Rᵢ. Subtraction also gives H₁ + R₂ = H₂ + R₁. The [vacuum tensor calculation](Exchange.md) gives nonzero coefficients for all three interactions. Ignoring the third changes the dynamics.

~~~text
fresh pumps → parent D → R₁ ────→ D in child 1 + fresh pumps → R₁₁, R₁₂
                       ↘ R₂ ────→ D in child 2 + fresh pumps → R₂₁, R₂₂
~~~

In flat coordinates place the parent exit at the origin and each child entrance at (ct,x) = (L,L nᵢ), with nᵢ the corresponding outgoing direction. Each trip takes L/c. The phase k(nᵢ·x−ct) is unchanged at that event. The children are 1.64639 L apart at equal time, hence spacelike separated. This is a central-ray timing prescription. It says nothing about overlap with the three pump packets or curvature along the trip.

## Turning a child changes the meaning of phase

Choose unit axes x̂ and ẑ. For direction n form a right-handed frame F with columns

    e = x̂ − nₓ (n+ẑ)/(1+n_z),      f = n × e,      n.

The positive circular polarization tensor is (e+if)⊗(e+if)/2. Rotate every direction and screen of child i by

    Uᵢ = F(Rᵢ) Z(γᵢ) F(D)ᵀ,

where Z turns the first two axes about the third. The child's D now lies along the parent's Rᵢ. A turn γ takes e+if to exp(−iγ)(e+if), so the tensor picks up twice the angle. To express the same physical field in the child's basis, multiply its coefficient by **exp(+2iγ)**. With tan(γ/2) equal to 3 and 1, the two multipliers are (7−24i)/25 and −1. Exact contractions using each rotated frame reproduce all nine local coefficients. This operation changes the receiver geometry. It requires no bend of the parent ray and evades no conservation law of an [aligned plane wave](Conversion.md).

## Follow a complex input

Use the [six-mode Hamiltonian](Detuning.md) with self shift one, both fixed offsets and duration 0.2078489890999059. Denote its outputs for a real seed x and real pumps (1, 8.005493439335382, 0.7) by rᵢ(x). An input phase φ and pump phases βᵢ on Hᵢ change Rᵢ to exp(iβᵢ−iφ) rᵢ(|x|). Substitution cancels the phases in all three quartet products. Choose βᵢ = −arg rᵢ(0.68) − 2γᵢ once in every local frame.

With unit transfer between events, x = 0.68 gives the two child inputs 0.67900260 and 0.67971446. Feeding the actual complex values into the same equations gives the following four amplitudes in prospective receiving frames.

| Source | First output | Second output |
|---|---:|---:|
| Child 1 | 0.678596 − 0.000165i | 0.679496 − 0.000058i |
| Child 2 | 0.678886 − 0.000047i | 0.679652 − 0.000017i |

Total initial action is 0.68² + 3(1 + 8.005493439335382² + 0.7²) ≈ 197.19618. Count the four remaining parent modes and all twelve child modes at exit. Counting the transferred pair again would create fictitious energy. The trajectories balance within 10⁻⁸. This is dimensionless action. The mode normalization and physical source energy remain undetermined.

An extra input phase 0.07 rad and additional rolls +0.01, −0.01 rad give changes 0.05 and 0.09 rad after two conjugations. This test isolates the phase effect. Changing a roll also turns the other five directions. Phase errors neither decay nor provide a second operand. The model implements conditional amplitude transfer. It lacks a Boolean gate and a demonstrated physical history channel.

## Count the other ways to reach a receiver

Three cells use 16 distinct directions because two are shared. Check every unordered incident pair i,j including repeats and every k different from both. An extra unit-frequency propagating wave is kinematically possible when

    Δ = | |nᵢ+nⱼ−nₖ|² − 1 | = 0.

Terms with k equal to i or j return an incident mode and require separate forward dynamics. Three positive frequencies can add to a null vector only in the collinear case. Harmonics, forward interactions and nonresonant transients are outside the count.

The [integer enumeration](../gravity_computer/handoff.py) finds the 36 intended ordered choices of the subtracted leg and incident pair, and no others. The minimum nonzero Δ is 72576/3453125. For an independent check on the origin of the four outputs take the ten incident directions, the original D and three sets of fresh pumps. A frequency-one term of degree five takes three positive and two negative legs. Count all 220 × 55 multisets, including repeated and canceling legs. Each output has just one match,

    S_child + H_child + D_parent − S_parent − H_parent.

The nearest competing sum is at least 128/1445 away in maximum coordinate distance. For each match, among subsets of two to four signed legs only the three parent legs sum to a null vector. The shared on-shell intermediate is the conjugated parent wave. This identifies a possible resonant route. A finite retarded solution still needs the envelope, propagator and all competing terms.

| Half-angle tangents | Cells | Directions | Extra triples | Smallest positive Δ |
|---|---:|---:|---:|---:|
| 1/3, 1 | 3 | 16 | 4 | 0.001353 |
| 3, 1 | 3 | 16 | 0 | 0.021017 |
| 3, 1 | 7 | 36 | 2 | 0.00009715 |
| 2/3, 2 | 7 | 36 | 0 | 0.0007542 |
| 2/3, 2 | 31 | 156 | 0 | 0.0000002101 |

Each child repeats the same two local rotations. The last row counts directions only. The tree need never have all the fields present at the same place and time. An extra match is a warning to compute the actual interaction, which can vanish by polarization or separation.

## What finite beams cost

For N distinct unit directions, let d be the closest chord distance. Spherical caps with half the minimum angular separation have disjoint interiors. Dividing their total area by 4π gives N(1−√(1−d²/4)) ≤ 2. Thus d² ≤ 16(N−1)/N² for N ≥ 2. The triple with the closest direction repeated twice and its neighbor subtracted has Δ = 2d². **A uniform positive gap for all such triples is impossible at unlimited depth with indefinitely many distinct directions.** This is a geometric statement. It does not estimate the amplitude of a nearly collinear interaction.

For a sufficient exclusion test, perturb each dimensionless four-vector by Euclidean norm at most ρ. The signed sum has norm at most 3√2 before the change. Its Minkowski square changes by at most 18√2 ρ + 9ρ². For three cells with rolls specified by 3,1, take ρ = 0.0008. The change is below 0.020371. For the 31-cell example take ρ = 8 × 10⁻⁹. These choices keep all initially nonzero defects away from zero. The desired interactions can also detune.

The [certified output interval](../results/detuning_bounds.txt) lies within 0.68 ± 0.027298. A passive scalar link with amplitude transmission from 0.99 to 1 therefore keeps both inputs inside [0.646,0.714], since 0.99 × 0.652702 = 0.64617498. This sufficient test assumes no other error and exact projection into the child mode.

What receiver could collect that much? At a fixed transverse plane let each component have angular spectrum supported inside a disk of radius kρ, k = 2πν/c. In the unitary two-dimensional inverse Fourier transform the prefactor is 1/(2π). Cauchy–Schwarz bounds pointwise intensity by π(kρ)²/(2π)² times total squared norm. Integrating over a disk of radius a bounds its fraction by (a kρ/2)². The same bound holds after summing polarizations or integrating over time for a common cap. A normalized receiving mode confined to the disk needs at least 0.99² of the squared norm to have overlap 0.99.

At 900 Hz the wavelength is 333 km. The two cap choices require **a > 1.31 × 10⁸ m** and **a > 1.31 × 10¹³ m** respectively. This is a necessary size for the chosen support and collection specifications. A receiver may accept a wider spectrum, use extended modes or exploit separated interaction times. A [finite wave calculation](PacketLink.md) propagates prescribed pulses through the two windows and bounds interference from the other directions. It leaves open which pulse the parent emits and which mode the pumps select. Absolute strain, backreaction, collapse and available gain cannot be inferred from these center and aperture tests.
