# Can a weak input steer an illuminated receiver?

A parent might send its answer by moving a pump pulse sideways. Give both children a bright gravitational probe to start with. The children could then look for a change in the field they already have, even if very little energy reaches an empty channel.

There is a difficulty in defining the change. In a free-wave expansion of Einstein's equations, nearly forward scattering can give a phase that grows as we admit smaller and smaller deflections. Comparing two placements of the same pump removes the singularity. **At 900 Hz with 1.431 × 10¹⁹ J in each beam and a 30,000 km shift, the weaker of two orthogonal output changes is below 1.248 × 10⁻²⁸ times the pump change** in the cubic channel studied here. Both receivers can overlap the incident probe.

[Move the pump](../examples/mounts.html) · [SDK](../SDK.md#move-a-gravitational-pump) · [Exact intervals](../results/bright.txt)

## What is held fixed?

Use positive lab covectors (ω,p), ω=|p|, phase exp(i(ωT+p·x)), and the real conjugate halves. Measure length in units ℓ=c/(2πf). Write n=p/ω. The spatial pump spectrum P lies in a radius r≤0.002 ball about +z and the probe h in the same radius about −z. The two transverse traceless polarizations have norm N(f)=‖ωf‖₂ in spatial momentum. Free energy is E₀N² with E₀=πc⁵/(2Gf) at central frequency f in Hz.

~~~text
word 0       pump P          fixed probe h        outgoing h + K(P)h
word 1       pump P shifted  fixed probe h        outgoing h + K(P shifted)h
                                                       ↓ subtract
                                         test two orthogonal field modes
~~~

Use the same coordinates, incident probe and receiving projections for both words. A displacement of magnitude ℓ|X| multiplies P by exp(ip·X), with sign set by the chosen displacement convention. The two words have identical pump energy and momentum. This comparison does not supply a device that moves the pump or subtracts the answers. Bounding the whole field difference allows any orthogonal readout, including one sensitive to phase.

The operator K keeps just S+H=D+R, with pump on S and D, probe on H and output on R restricted to the probe ball. Start with t=(S−D)²≥η>0 in signature −+++. For test g the [four-leg calculation](Transfer.md#a-measurement-with-a-well-defined-limit) gives

    ∫ ω_R conjugate(g_R) · K(P)h_R d³p_R
      = −iπ ∫ V(P_S,h_H,conjugate(P_D),conjugate(g_R)) dΓ.

Here dΓ is the four spatial measures with the four conservation deltas. Set s=−(S+H)², u=(H−D)², a=1−r² and Q=ω_S ω_H ω_D ω_R. The vertex norm is at most s³/(2tu), with s≤4√Q and u≥4a√Q. This convention already counts both directions of the pump beat.

## Which part diverges?

For compact spectra smooth after extension by zero, the unshifted term has an explicit leading part. Let U=∫ω²|P|² d³p and M=∫ω²n|P|² d³p. On the probe ball,

    Kη(P)h(p) = −2π² i log(1/η) [ω U − p·M] h(p) + finite part + o(1).

To see the coefficient, fix outgoing D,R. In the center of momentum the incoming directions are θ and −θ, the outgoing ones φ and −φ. Put b=|θ−φ|. Then t=sb²/4. Each pair measure at fixed total four-momentum is ω_S ω_H dΩ/2 in the incoming case, with the analogous outgoing formula. Indeed d³p/ω is invariant and the center-of-momentum radial delta gives 1/2.

At forward coincidence the leading vertex is 2s/b² times the identity pairing S with D and H with R. From the [helicity table](Cubic.md#a-uniform-bound-over-all-screens), both diagonal entries approach this coefficient, while the exchange entry has no pole. Choose a common smooth screen at matching directions. Rotations from the scattering plane on each incoming and corresponding outgoing leg cancel to leading order. Equivalently tV is smooth there by the tensor recursion with the sole singular denominator cleared. The coefficient at coincidence is independent of the approaching plane.

The angular integral of b⁻² with b≥2√(η/s) contributes π log(1/η) plus a finite term. Subtracting the diagonal value leaves an integrable O(1/b) kernel. The external factor is −iπ/ω_R. Multiplication by ω_D ω_R/2 and 2s, with s=2ω_D ω_R(1−n_D·n_R), gives the displayed coefficient after integrating D. The caps keep s away from zero. For smooth data the subtracted integrals converge uniformly on the compact output cap.

The divergent part acts as an infinitesimal translation in space and time. For a fixed nonzero smooth probe the full probe-cap field difference between two smooth pump responses therefore has a cutoff-free limit **exactly when their four moments (U,M) agree**. Otherwise the affine function ΔU−n·ΔM cannot vanish on an open angular patch. This is a statement about the indicated cutoff, coordinates and perturbative coefficient. Removing a separate time origin for each word would change the observable. The calculation proves no resummed field or physical divergence of an isolated experiment.

## First bound the change relative to the probe

For a translated pump the vertex acquires the factor exp(i(p_S−p_D)·X)−1 after subtraction. Its magnitude is at most two and at most |X| |p_S−p_D|. Write b₀=|n_S−n_D|. The [frequency inequality](Transfer.md#why-the-frequency-change-costs-two-powers-of-width) and nullness give

    |p_S−p_D|² = ω_S ω_D b₀² + (ω_S−ω_D)² ≤ (1+r)² b₀²/a.

Fix the two pump directions and use Cauchy–Schwarz on the conservation deltas. In the first square eliminate p_R and ω_D, in the other p_H and ω_S. The two frequency derivatives are at least 2a. Using ω²P in dω dΩ and ωh in d³p cancels the radial weights in 8Q/(at). Testing the output in N contributes at most 1+r. The resulting angular kernel is bounded by

    4π(1+r) min(2,L b₀)/(a² b₀²),       L=(1+r)|X|/√a.

A disk of chord radius x has area πx². Filling the nearest rings first bounds either row or column integral over the pump cap. Its equivalent chord radius is c₀=√[2(1−√a)]. Integrate min(2,Lx)/x from 0 to c₀ and write J(z)=z up to 2, J(z)=2+2 log(z/2) above 2. For A=N(P), H=N(h) and response difference Y, Schur's inequality gives

    N(Y) ≤ 8π² (1+r) J(L c₀) A² H / a².

The omitted disk has integral going to zero for fixed X. Hence the translated difference converges in the output norm for square-integrable data, without requiring derivatives of the pump or probe. The common phase of each separate response can still be undefined. This bound goes to zero with the translation. It compares the output with a possibly very bright probe.

## Now pay for the actual signal

The shift might hardly change the incident pump. Define D_X=N((exp(ip·X)−1)P). We need a bound proportional to D_X itself. Taking absolute values of the two cubic terms separately would restore the singularity.

Disintegrate dΓ by the conserved total four-momentum. In each pair use normalized angular data such as

    F(θ) = √(ω_S ω_H/2) (ω_S P_S)(ω_H h_H).

Its squared norm integrated also over total four-momentum is A²H². For an N-unit output test, the analogous outgoing function has norm A. The remaining angular multiplier is bounded by

    π(1+r) s³/(4tu√Q) ≤ 4π(1+r)/(a |θ−φ|²).

The lab spatial momentum of S is affine in θ for fixed total momentum, since the boost is linear. Put the polar axis along the linear part of p_S·X. The two phases are α=c+vx, β=c+vy where x,y are polar cosines. If v=0 the difference vanishes. Integrating inverse squared chord over relative azimuth costs π/|x−y| by the identity

    (1−xy)² − (1−x²)(1−y²) = (x−y)².

Young's inequality on the azimuthal circle gives that same cost on L². Change to α,β with square-root Jacobians. The interval scale cancels against |x−y|. Where data are nonzero, |α−β|≤2r|X| because both pump momenta are in the same ball.

Let q(α) be distance to 2π times the integers and d(α)=|exp(iα)−1|. For |α−β|≤π use

    |exp(iα)−exp(iβ)|/|α−β| ≤ 1 ≤ (π/2) [d(α)+d(β)]/[q(α)+q(β)].

Ignore the measure-zero simultaneous zeros. The kernel 1/(q(α)+q(β)) restricted to this range has norm ≤2π. Use the Schur weight q⁻¹ᐟ². Each interval of length 2π covers [0,π] twice after folding. Extending that folded integral to infinity costs twice the integral of t⁻¹ᐟ²/(1+t), which is 2π. This gives π² with each of the two weights d. For |α−β|>π use the triangle inequality on the numerator. Integrating the inverse phase distance in both directions costs 2 log₊(2r|X|/π), where log₊ is the positive part, zero also at argument zero.

In each weighted term one pump factor now has norm D_X. Integrate over total momentum by Cauchy–Schwarz. Thus

    N(Y) ≤ [8π²(1+r)/a] [π² + 2 log₊(2r|X|/π)] A H D_X.

A common phase offset in the weight also works because it cancels from α−β. One may minimize D_X over that offset. This estimate applies to a translation of a fixed spectrum, not arbitrary rough data of equal four-momentum.

For two orthogonal receiving subspaces the smaller projected norm is at most N(Y)/√2. At r=0.002 and the stated equal energies, the two ratios below are upper bounds, rounded outward.

| Shift | Smaller change / incident probe | Smaller change / pump difference |
|---:|---:|---:|
| 3,000 km | 1.434 × 10⁻³⁰ | 1.248 × 10⁻²⁸ |
| 30,000 km | 1.434 × 10⁻²⁹ | 1.248 × 10⁻²⁸ |
| 300,000 km | 6.916 × 10⁻²⁹ | 1.747 × 10⁻²⁸ |

At 900 Hz one inverse width ℓ/r is about 26,507 km. At 30,000 km, even optimizing the bound over the energy division gives a necessary total energy above 2.29 × 10⁴⁷ J for both changes to equal the input change. Indeed A H≤(A²+H²)/2. The perturbation expansion is uncontrolled at this extrapolation.

## A test with a known answer

Fix total momentum (2,0,0,0), outgoing pump direction +z and matching equal helicities. Use a constant incoming pair on the chord disk 0≤b≤r. Take the same transverse axis for both members of each antipodal pair in the scattering plane convention. Opposite screen rotations cancel within each pair. The vertex is 32/[b²(4−b²)]. For a transverse shift set y=r|X|. After removing 8π² i the angular integral is

    I(y) = ∫₀¹ [1−J₀(y u √s)]/(u s) du,      s=1−r²u²/4.

Here J₀ is the azimuthal average of the cosine. In its series, term k≥1 uses the integral of u^(2k−1) s^(k−1), a rational polynomial moment. Sum 94 terms at r=1/500. The omitted tail is bounded by the next term using s≤1 and decreasing alternating magnitudes from that point. The [integer endpoints](../results/bright.txt) give 3.350900294161 < I(32) < 3.350900294162. Direct azimuthal integration and radial Bessel quadrature agree within 2 × 10⁻¹⁴ in the recorded cases.

Doubling y from 2048 gives an increment of 0.6931425, close to log 2. Indeed changing variable to u√s replaces the measure by inverse radius plus an integrable correction. The large-argument decay J₀(x)=O(x⁻¹ᐟ²) then gives I(y)=log y plus a constant and a vanishing error. A single total momentum is a test of the kernel. It does not by itself prove sharpness for finite packets.

The experiment concerns differences of actual gravitational probe fields. A phase reference, the source of the displacement, other interaction channels, propagation to separate children and the nonlinear remainder still need a common spacetime model.

The [frequency receiver](Passband.md) asks what survives when the instrument averages a complex wave for a finite time and collects all the resulting flux. This observable can compare pumps with different energies even when their unreferenced fields have no common limit.
