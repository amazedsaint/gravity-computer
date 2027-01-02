# Does a narrower receiver reveal a larger signal?

Suppose a gravitational wave crosses a bright probe. Look at one frequency band of the outgoing probe. Energy can move across the edges of that band even when almost no energy enters the beam as a whole. Could a sufficiently narrow receiver turn that small deflection into a large response?

**For the cubic interaction considered here the answer is bounded uniformly in the averaging time.** At 900 Hz with 1.431 × 10¹⁹ J per beam and fractional wavevector radius 0.002, one second of averaging gives an interference magnitude below 1.367 × 10⁻³¹ of the incident probe energy. Even an arbitrarily long average gives a bound below 6.721 × 10⁻²⁹. These numbers are ceilings. Neither is a measured signal.

[Adjust the receiver](../examples/leveling.html) · [SDK](../SDK.md#narrow-the-receiver) · [Integration checks](../results/passband.txt)

## What reaches the meter?

~~~text
  incoming probe h      outgoing h + Kh       complex envelope at each angle
          →       pump        →                 ↓
                                      average the last T seconds
                                                ↓
                                      integrate outgoing flux
                                      over the full record
~~~

Keep the outgoing directions and both polarizations separate. Assume supplied complex quadratures in the positive-frequency band. Mix down at central frequency f₀ in Hz. At every time average the past T seconds, divide by T, then measure squared magnitude. Include the whole outgoing pulse and the filter tail in the flux integral. This filter has finite memory. The observation is allowed the entire record. Integrating the energy of a free pulse over all space over and over would be a different, divergent quantity.

Use ω=frequency/f₀ and spatial momentum p in units of 2πf₀/c. Then ω=|p|. Integration of a sinusoid over the averaging interval gives, up to a phase, sinc x = sin(x)/x with x=πf₀T(ω−1). Its power response is W(ω)=sinc² x. The first zero on either side lies 1/T Hz from center. By Parseval the filtered free energy is E₀∫ω²W|h|² d³p, with E₀=πc⁵/(2Gf₀). A reference delay or phase after mixing cannot change this integral. A carrier offset changes W.

The ideal filter is causal on the supplied envelope. Extracting quadratures from a real field, collecting the whole angular output and maintaining a reference in the same spacetime are physical tasks. No such detector is assumed to regenerate a gravitational input.

## Why the forward phase cancels

Use the selected vacuum term S+H=D+R. P occupies a spatial ball of radius r≤0.002 about +z, the probe h the opposite ball. S,D are pump legs, H,R are probe legs. Set a=1−r², Q=ω_S ω_H ω_D ω_R and s=−(S+H)², t=(S−D)², u=(H−D)² in signature −+++. Start with t≥η>0. Write A=‖ωP‖₂ and B=‖ωh‖₂.

The [four-leg reciprocity calculation](Transfer.md#a-measurement-with-a-well-defined-limit) gives a skew operator K in the inner product with weight ω. Set M(ω)=ωW(ω). Exchange the incoming and outgoing pairs in the conjugate of the interference term. With dΓ the product of spatial measures and the four conservation deltas,

    Δ = 2 Re ∫ ω² W conjugate(h)·Kh d³p
      = π ∫ (M_R − M_H) Im V(P_S,h_H,conjugate(P_D),conjugate(h_R)) dΓ.

Here E₀Δ is the cross term in the energy. We omit the square of the cubic response and higher-order terms. The subtraction takes place inside the physical quadratic measurement. It requires no knowledge of the input word. Comparing symbols experimentally would still require two runs.

For a Lipschitz function M, the [frequency exchange bound](Transfer.md#integrating-through-zero-transfer) immediately gives

    |Δ| ≤ 80 r² Lip(M) A² B².

The squared sinc is the characteristic function of the difference of two independent uniform times in [0,T] at angular detuning 2πf₀(ω−1). The mean absolute difference is T/3, so Lip(M) ≤ 1+(1+r)2πf₀T/3. This bound grows with T. The receiver has another property that does not.

## The cost of one sharp spectral edge

For any real M of bounded variation on [1−r,1+r] we obtain

    |Δ| ≤ (4π³/a) TV(M) A² B².

To prove this, decompose the four-leg measure by total four-momentum. For a fixed total, use the incoming and outgoing pump directions θ and φ in the center of momentum. The incoming measure is ω_S ω_H dΩ/2 because d³p/ω is invariant and the radial delta gives 1/2. Take the incoming product F=√(ω_S ω_H/2) (ω_S P_S)(ω_H h_H), and the corresponding outgoing product. Their L² norms, including the total momentum integral, are each A B.

Using the polarization bound s³/(2tu), the remaining absolute multiplier before the mask difference is at most

    πs³/(4tu√Q) ≤ 4π/(a |θ−φ|²).

Indeed t=s|θ−φ|²/4, s≤4√Q and u≥4a√Q. A boost is linear. At fixed total, the probe frequency is the same affine function of θ on the incoming pair and φ on the outgoing pair. Thus **a frequency threshold becomes a circle on the sphere**. If the frequency is constant, the difference vanishes.

For the indicator of a half-line, the multiplier survives only across this circle. Stereographic projection from a point of the circle maps it to a straight line. The square roots of the two area Jacobians cancel the chord factors exactly. In the plane the kernel between (x,v) and (−y,w), x,y>0, is

    1 / [(x+y)²+(v−w)²].

Convolution in the tangential coordinate costs π/(x+y). Schur's weight x⁻¹ᐟ² gives the remaining π since ∫₀^∞ u⁻¹ᐟ²/(1+u) du=π. The opposite block has the same bound. The two blocks have disjoint domains and ranges, so the joint cost is π². This holds even as the circle shrinks.

Represent a bounded-variation mask by its signed superposition of thresholds plus a constant. The constant drops out. Take absolute values against its variation measure and integrate over total momentum by Cauchy–Schwarz. The same majorant is integrable without the t cutoff, which justifies removing it by dominated convergence for square-integrable packets. Changes to the convention at single frequency values are immaterial. The same argument works with thresholds of any fixed linear functional of a probe four-momentum when the action weight M is expressed in that coordinate.

A test of the constant uses inverse square-root profiles on either side of a cut. Normalize both over log width L, with their outer endpoints the same distance from the edge. After azimuthal integration their pairing is π∫₀ᴸ(1−v/L)/cosh(v/2) dv. It rises from 4.9630 at L=4 to 9.8471 at L=1024 and tends to π². This tests the angular kernel on one sphere. It does not establish sharpness for a product of finite packets.

## How much variation can all the sidelobes add?

The total variation of sinc² on the entire real line is exactly **e²−5**. Each positive sidelobe has a single maximum at xⱼ in (jπ,jπ+π/2), j≥1, where tan xⱼ=xⱼ. Its height is 1/(1+xⱼ²). The central lobe contributes two and each pair of sidelobes contributes four times its height.

Here is a derivation of the sum. The nonzero roots of sin x−x cos x are real. At a root, y(v)=sin(xv) solves −y″=x²y with y(0)=0 and y′(1)=y(1). Integrating by parts gives

    x² ∫ |y|² = ∫ |y′|² − |y(1)|² ≥ 0

by Cauchy–Schwarz. Each nonzero root is simple since the derivative is x sin x. The even entire function F(z)=(z cosh z−sinh z)/z³ has order one and F(0)=1/3. Hadamard factorization, pairing the opposite zeros and using evenness to eliminate a linear exponential, gives

    F(z) = (1/3) ∏ (1+z²/xⱼ²).
    F′(1)/F(1) = 2 Σ 1/(1+xⱼ²) = (e²−7)/2.

Thus TV(W)≤e²−5 and TV(M)≤2r+(1+r)(e²−5). As an independent coarse check, xⱼ>jπ gives TV(W)≤8/3 directly. The [integer series check](../experiments/resonance/passband.py) encloses the exact whole-line value between 2.38905609893065 and 2.38905609893066. Locating 4096 maxima numerically yields 2.38895717661 before adding the tail, bounded by 4/(4096π²).

## Can both outputs gain energy?

Take W and 1−W as the two scores of the same outgoing field. These define a partition of energy. A physical splitter would still have to be derived. Adding the two interferences gives the whole-beam result. If both are positive, the smaller is at most 40r² A² B². In the stated example that is below 3.616 × 10⁻³⁵ of incident probe energy, or 5.174 × 10⁻¹⁶ J. Larger positive readings in one band must be accompanied by loss elsewhere up to the whole-beam allowance.

A word could control the distribution instead. Keep h fixed and use two arbitrary pump spectra of norms A₀ and A₁ separated by D in the same energy norm. Expand the difference of the two pump products into two terms, one containing the difference in each slot. The circle argument uses only the product of the four norms. Thus

    |Δ₁−Δ₀| ≤ (4π³/a) TV(M) (A₀+A₁) D B².

There is no equality-of-moments requirement on the pump states for this diagonal measurement. The bound is on an energy difference. It cannot be substituted for a bound on the complex field needed to drive the next gate.

## A detector with a clock can give a different answer

Take two smooth orthonormal packets h₁,h₂ with disjoint frequency supports. Use the action inner product. Launch (h₁+i h₂)/√2 and project on (h₁+h₂)/√2 at a fixed origin. Let ℓⱼ be the mean value on each packet of ωU−p·Mₚ, where U,Mₚ are the pump energy and momentum moments. The [forward term](Bright.md#which-part-diverges) multiplies each component by −2π²i log(1/η) times that generator. Interference in the projected intensity contains

    π² (ℓ₂−ℓ₁) log(1/η).

A fixed coherent projection can retain the common translation. A detector translated along with the field would define a different measurement. A divergent perturbative coefficient does not show an infinite observable or usable amplification.

The finite-memory bounds concern one signed cubic term, measured through a diagonal spectral weight. The next physical question is how the reference, source and detector clocks propagate in the same geometry, including backreaction. Neither a mathematical filter nor an angular projection supplies two reusable waves.

## What changes if the receiver closes early?

A displacement in time leaves the energy of a whole pulse unchanged. A short exposure can lose energy at one end and gain it at the other. [Follow the pulse](Arrival.md) using four earlier timing measurements and include their energy in the same budget.
