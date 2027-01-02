# Did the wave gain energy or just change direction?

A detector looking at an empty patch of sky can suddenly light up because a bright beam turned slightly. To test amplification, collect the whole beam as well. In a nearly head-on encounter of gravitational waves the two measurements answer different questions.

Consider the cubic response of a probe to a single fixed pump in vacuum. **At 900 Hz, with 2.862 × 10¹⁹ J in the pump and fractional wavevector radius 0.002, the interference with the incident probe changes its total energy by at most 1.447 × 10⁻³⁴ of the incident energy at this order.** For two disjoint receiving patches across an angular boundary from the probe, the smaller generated amplitude norm is at most 3.995 × 10⁻²⁹ of the incident norm. The pump may overlap itself completely in angle. These estimates concern a specific term in a weak-field expansion.

[Change bandwidth](../examples/line.html) · [Exact quartet](../results/transfer.txt) · [Calculate in Python](../SDK.md#distinguish-deflection-from-energy-transfer)

## A measurement with a well-defined limit

Use lab covectors (ω,p) with ω=|p| and n=p/ω. Measure momenta in units of a central wavenumber. The positive half of the pump P lies within a spatial ball of radius r≤0.002 about +z, the probe h within the same radius about −z. Each real field includes the conjugate half. Every leg is transverse and trace free. Define N(f)=‖ωf‖₂ in spatial momentum and the two polarization components. Its square times E₀=πc⁵/(2Gf₀) gives free energy at central frequency f₀.

~~~text
pump S       +       probe H        →      pump D       +       probe R
   near +z             near −z               near +z             near −z

             momentum exchanged         S − D = R − H
~~~

Let K h be just the signed free radiation from S+H−D, using P on S and its conjugate on −D. Compress the response to the probe ball. Use s=−(S+H)², t=(S−D)² and u=(H−D)² with signature −+++. First retain t≥η for η>0. Write dΓ for all four spatial momentum measures with the four conservation deltas. In the [Einstein scattering convention](Cubic.md#exact-local-response) the pairing with a test g is

    ∫ ω_R conjugate(g_R) · (K h)_R d³p_R
      = −iπ ∫ V(P_S,h_H,conjugate(P_D),conjugate(g_R)) dΓ.

V includes the full four-leg contraction at this order. It contains the distinct signed leaves already. Integrating over both pump momenta includes both directions of the beat. Adding another copy would double the response.

Exchange (S,H) with (D,R). The cutoff and measure stay fixed. The contraction goes to its complex conjugate with h and g interchanged. To check this in the center of momentum, the equal-helicity element is s³/(2tu) and the mixed block has real diagonal and exchange entries u³/(2st) and t³/(2su). The scattering plane fixes a shared normal for the four screens. Reversal leaves that choice available, and unitary screen changes preserve the adjoint relation. The tensor is on shell and gauge terms decouple. This is also a consequence of reciprocity of the real four-leg vertex away from the singularities.

Thus K is skew-adjoint in the action inner product weighted by ω at each positive cutoff. Boundedness here follows from the angular estimate below with the singularity cut out. The interference term in that action vanishes. In lab energy the same exchange leaves one frequency difference,

    Δ = 2 Re ∫ ω² conjugate(h) · K h d³p
      = π ∫ (ω_R−ω_H) Im V(P_S,h_H,conjugate(P_D),conjugate(h_R)) dΓ.

Δ is the linear cross term in N(h+K h)². It excludes the square of the response and its interference with higher orders. We can remove the cutoff from this paired expression even when the field itself has an ambiguous forward phase.

## Why the frequency change costs two powers of width

Put a=1−r², b=n_S−n_D, m=(n_S+n_D)/2 and v=(p_H+p_R)/(ω_H+ω_R). Since R and H are null, the frequency difference equals v dotted into their spatial difference. Conservation gives

    (ω_R−ω_H)(1−v·m) = (ω_S+ω_D) v·b/2.

Each direction lies within arcsin r of its axis. Opposite caps have 1−n·n′≥2a. The vectors b and m are perpendicular. The angle of −v from m is at most twice arcsin r, so |v·b|≤2r√a |b|. Hence

    |ω_R−ω_H| ≤ (1+r) r |b|/√a.

The small energy change is real. A [rational example](../experiments/resonance/transfer.py) scatters in the xz plane through angle 2 arctan(1/2000) in the center of momentum. Boost along x by rapidity 2 arctanh(1/4000). The lab frequency change is −32000000/64000011999999. All four legs lie in the stated balls. The equal-helicity vertex in half-normalized circular units is 16000008000001/4000000. With the incident product in phase quadrature the exchange factor after removing the common 2π is −32000008/15999999. All sixteen reversed contractions agree by exact arithmetic. This checks a pointwise coefficient. Plane waves alone have no finite packet energy.

## Integrating through zero transfer

Set Q=ω_S ω_H ω_D ω_R. Since s can be evaluated on either incoming or outgoing pair, s≤4√Q. Similarly u≥4a√Q. The polarization norm is bounded by s³/(2tu)≤8Q/(a t).

Fix n_S,n_D. Use ω²P as normalized data in dω dΩ on the two pump legs and ωh in d³p on the probe legs. Then the multiplier bound becomes 8/(a |b|²) because t=ω_S ω_D |b|². Cauchy–Schwarz on dΓ groups (S,H) against (D,R). In the first square eliminate p_R by momentum and ω_D by energy. The derivative is 1−n_D·n_R≥2a. The constraint is monotone and any root in the caps is unique. The other square gives the same cost by reversing the legs. Including the outer π, this leaves the angular kernel

    (4π/a²) |ω_R−ω_H| / |b|².

Apply the frequency inequality before taking angular norms. On the unit sphere the area within chord distance x of any point is πx². Our cap has area 2π(1−√a). Centering a cap of this area on the evaluation point maximizes the integral of inverse chord by filling the nearest rings first. Its integral is 2π√[2(1−√a)]. The same bound holds in the other variable. Schur's test therefore gives

    |Δ| ≤ 80 r² N(P)² N(h)².

The [rational upper estimate](../results/transfer.txt) for the coefficient is 79.115716. The omitted near-diagonal contribution goes to zero since an inverse chord integrated over a disk of chord radius x costs only 2πx. This proves convergence of the energy cross term. The undifferenced action kernel can still have a logarithmic divergence.

## What reaches two empty channels?

Suppose both receivers are inside the probe ball in disjoint patches on one side of a great circle. The incident probe lies on the other side. Use g supported in the union of the receiving patches. Fix n_H,n_R instead, using t=ω_H ω_R |n_H−n_R|². The same Cauchy–Schwarz calculation now integrates the pump momenta. The output norm test on ω K h costs at most one extra ω_R≤1+r relative to four N-normalized data.

The angular kernel |n_H−n_R|⁻² across the circle has norm at most π². Stereographic projection from the circle cancels the chord denominator against the two square roots of the area Jacobians. Integrating parallel to the boundary costs π/(x+y), where x,y are the positive distances to it. Schur's test with weight x⁻¹ᐟ² gives the other π. This [half-plane argument](Forward.md#a-sharp-limiting-bound-without-an-inverse-gap-penalty) needs no positive angular gap. Absolute integrability for each pair of data gives the limiting pairing by domination.

The joint amplitude norm divided by N(h) is at most 4π³(1+r)N(P)²/a² < 125 N(P)² for nonzero pump. Add the squared norms of the two orthogonal projections. The smaller gain is bounded by 125 E/(√2 E₀) at pump energy E. The bound holds for a probe difference as well because K is linear at fixed pump. At 900 Hz, reaching unity in both cubic terms requires at least 7.164 × 10⁴⁷ J. Extrapolation there is uncontrolled.

Reducing r by half divides the total energy interference bound by four. It leaves this angular transfer ceiling unchanged. The two ceilings refer to different measurements. In particular the cross term vanishes in an empty patch because there is no incident field there.

## Could a weak signal steer a stronger probe?

Put the bit on the pump instead. Supply a bright fixed probe and measure the difference between the two outgoing fields in each receiving patch. Use the same patches and the same separating circle for both words. The energy budget E now pays for **both** the pump and the probe in each run. Let U=E/E₀.

The angular proof used only the product of the norms of the two pump legs. Thus its joint output bound is 125 N(P₁) N(P₂) N(h) even for different pump spectra in the two slots. Join the two incident states by a straight segment. The direct sum norm stays below or equal to √U by convexity. At each point the derivative is a sum of three terms, one for each changing slot including the conjugate. For pump and probe differences p,q its joint norm is at most

    125 [2 N(P) N(h) N(p) + N(P)² N(q)].

For fixed h the first coefficient inside brackets is at most U. A weak pump acting on a bright probe still has to pay for the probe. If both beams encode the bit, take x=N(P)²/U for U>0. Cauchy–Schwarz bounds the bracket by

    U √[4x(1−x)+x²] √[N(p)²+N(q)²].

Since 4−3(4x−3x²)=(2−3x)², the new factor is at most 2/√3. Integrate along the segment, then use orthogonality to select the weaker output. At 2.862 × 10¹⁹ J total per word and 900 Hz the ratio of the smaller output separation to the joint incident separation is below 3.995 × 10⁻²⁹ for a fixed probe and 4.613 × 10⁻²⁹ when both beams vary. The SDK function [forward_symbols](../SDK.md#distinguish-deflection-from-energy-transfer) uses these two budgets.

This argument leaves open a receiver already illuminated by the incident probe, other signed terms, higher orders and nonlinear backreaction. In a bright channel the relevant experiment is a phase comparison against a specified reference, with both words propagated through the full interaction.
