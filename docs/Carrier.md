# Can the same carrier frequencies supply every generation?

**A finite set of positive carrier centers cannot feed itself at the fixed crossing if every route preserves frequency.** A complete tree of d quartic interactions needs d+1 different centers at its input boundary, spanning a ratio (8/5)ᵈ. The obstruction concerns a stationary implementation of one local geometry. The scalar operation remains well defined in normalized spectral coordinates.

[Crossing geometry](Resonance.md) · [Polarization line](Helicity.md) · [Seven interactions per NAND](Arms.md) · [Lean proof](../formal/Carrier.lean)

## What must stay fixed

Use the covectors of the [local calculation](Resonance.md#geometry-and-normalization) at t = 1/2. Allow a common positive frequency scaling at each vertex. Require the time components to have those ratios relative to **one clock**, and require elastic propagation between vertices. Separate beam directions, phases and scalar gains are allowed. No device translates a carrier or converts one carrier to a range of others.

For example, in a stationary region with timelike Killing field X, the magnitude of the carrier covector evaluated on X supplies a conserved frequency along a null geodesic. The derivative of the contraction along the ray vanishes by the geodesic and Killing equations. Local frames at rest with respect to X measure the four frequencies and the output with a common lapse factor at each event. Such factors cancel in a local ratio. Taking arbitrarily boosted local frames while retaining the same time-component ratios in the stationary clock would require an additional argument.

The [time-dependent experiment](Conversion.md) changes this assumption. Two pulses achieve both frequency shifts for four prepared beams. A separate [momentum constraint](ConversionProof.md) still blocks direct reuse in an aligned sequence.

## Frequency arithmetic

Write x for each positive slot's frequency and y for the magnitude in each conjugated slot. For a vertex at scale s, the [signed interaction](Resonance.md) gives

    x = s,      y = 5s/8,      ω = x+x−y−y = 3s/4.

Consequently an output at ω requires two copies at 4ω/3 and two at 5ω/6. Equal positive carriers on all four arms would give zero output frequency. The [quartet](Arms.md) sends the **same logical envelope** to different slots by assumption. Physical equality of their carrier frequencies is incompatible with this crossing.

Suppose a finite nonempty pool of positive centers could make every one of its outputs using the same pool. At the largest center ω the required 4ω/3 is already outside. This proof requires only the high-frequency demand. It allows the gains to be arbitrarily large.

## A stronger obstruction for cycles

Following a dependency backwards through i high slots and j low slots gives the relative frequency

    r(i,j) = 8ⁱ 5ʲ / 6ⁱ⁺ʲ.

All pairs (i,j) give distinct ratios. Cross-multiply any proposed equality with r(k,l). If the depths i+j and k+l differ, cancel the common power of six. One side is divisible by three, whereas the remaining product of powers of eight and five is not. At equal depth, cancel equal denominators. The powers of two in the two numerators force i = k and hence j = l.

It follows that even a single exact cycle of positive carriers is impossible. This holds if only one slot per vertex comes from a preceding vertex and the other slots use external supplies. In a finite pool, any sufficiently long dependency chain would repeat a center. Every nonempty walk has a ratio different from one.

## Bandwidth at finite depth

A complete tree takes all high and low predecessors at every level. At depth d both extremes and all intermediate choices of i from zero through d occur. The smallest and largest frequencies are ω(5/6)ᵈ and ω(4/3)ᵈ. Their ratio is (8/5)ᵈ ≥ 1+3d/5 and exceeds any fixed bandwidth ratio for sufficiently large d. The count concerns exact centers, without a claim that a detector can resolve them.

| Complete quartic depth | Distinct input centers | Ratio of largest to smallest |
|---:|---:|---:|
| 1 | 2 | 1.6 |
| 2 | 3 | 2.56 |
| 3 | 4 | 4.096 |
| 4 | 5 | 6.5536 |
| 8 | 9 | 42.94967296 |

One [NAND circuit](Arms.md) uses both the T output directly and a fourth-power operation S on T. Their weighted sum must reach the same destination at the same carrier. Working backwards from one desired center, the direct term requires three full generations and the longer term requires four. Across all external input slots this calls for **nine distinct centers**, four from depth three and five from depth four. Their sets are disjoint by the depth argument. Their combined span is 6.5536. Different tracks can need different subsets of these centers.

A circuit with two NANDs in succession need not be a complete depth-eight tree. Fresh references can terminate paths early. An infinite nonrepeating chain taking just one predecessor per vertex can even stay in a bounded band. Starting at one, take the high predecessor when the current value is at most one, and the low predecessor otherwise. This keeps the entire chain in [5/6, 4/3]. The unbounded bandwidth claim uses the complete tree hypothesis.

## What would make a finite design possible?

For a finite target depth, one can specify scale copies backwards from the outputs. For each requested center ω, identify a normalized spectral coordinate ξ and assign the same desired envelope at the corresponding coordinates on the high and low carriers. At this one vertex the signed sum maps frequencies (4ω/3)ξ and (5ω/6)ξ to ωξ. The [polarization calculation](Helicity.md) then acts on four amplitudes at that common normalized coordinate. A physical implementation still has to supply those copies, maintain phase and line alignment, separate undesired interactions, compensate frequency-dependent coefficients and deliver the required masks and delays. The four-arm path count for one normalized operation does not price these extra copies.

A time-dependent geometry, frequency conversion, a different crossing or tolerance of finite detuning changes the problem. [Vacuum I, Co2.1–2.2][co] permits dilation and [Vi1.2][vi] uses shifts or dilations in its spectral description. Those maps need their own conversion estimates. The stationary restriction does not follow from that manuscript.

Run `lean formal/Carrier.lean`. The standard-library proof checks the frequency identities, finite maximum argument, distinct rational scales, exclusion of a cycle and bandwidth arithmetic. The hypotheses about clocks, propagation and the physical interpretation of slots are external.

[co]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15931-L15962
[vi]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17903-L17917
