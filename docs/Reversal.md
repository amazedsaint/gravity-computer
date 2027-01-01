# Can changing direction rescue a gravitational wire?

**One input can be reached repeatedly.** Tilt the entire row of gates relative to a passing gravitational wave. At either of two angles the outgoing carrier of each gate can reach the first high-frequency slot of the next one. There is a continuous vacuum metric for every finite row. The calculation starts with the wave vector and polarization of the [local fourth-order term](Resonance.md). It assumes that this term becomes a free plane probe at the event. Its finite amplitude and wavefront have never been derived from a localized parent.

**Two separated inputs are harder.** Reversing the direction of the background between pulses sends two different parts of an incident front to one slot each at two distinct events. The spacetime used in this calculation has a missing boundary that can influence both receivers. This second example fails a causal test.

[Try changing the angle](../examples/axis_lab.html) · [SDK](../gravity_computer/reversal.py) · [Interval certificate](../results/reversal_certificate.txt) · [Numerical traces](../results/reversal.txt) · [Tabletop experiment](Tabletop.md)

## Count the terminals first

The [seven-interaction NAND](Arms.md) sends each data track to a quartet of terminals. Two children need eight delivered signals even before their other operands and references. The [December 31 construction](Sources.md) uses separate paths and a final mask train in Vacuum I, Cc3.1, Co2 and Cp2.1. We checked the source again at the pinned revision. A single successful ray would cover just one term in that schedule.

Use the [conversion conventions](ConversionProof.md), with axes X,Y,Z for a gate and x,y,z for the background. In a flat region let the unit background direction z have gate components (m,b,k). Write ℓ = ω(1−n·z) for the positive null momentum of a ray traveling along n. Use positive frequencies before conjugating the low arms. At unit scale the momenta are

    high 1,2       1 ± m
    low  3,4       (5 ± 4b − 3k)/8
    output K       3(1+k)/4.

A sequence preserving the same null translation carries each ℓ unchanged. If four incident values are within ε of a common value, the signed sum is at most 4ε. Exact equality of all incident values forces m=b=0, k=−1 and ℓ=1. K then has zero momentum across the next wave. **Rotating a common axis cannot turn four copies of a single momentum into an advancing output.** This also follows by the signed sum alone without the particular shape. Independent pumps or distinct incident momenta escape this argument.

## A row of gates with one recurring slot

Ask for less. Leave the other three terminals to future work. Can a gate send K to slot 1 of another gate with exactly the same orientation, scale and polarization line? Both travel in the negative direction of their own covector's spatial part. Equality of their ℓ values requires

    ℓ = 1+m = 3(1+k)/4
    25ℓ² − 42ℓ + 9 = −9b².

The second identity follows from m²+b²+k²=1. Conversely, anywhere the quadratic is nonpositive, choose m=ℓ−1, k=4ℓ/3−1 and either real b satisfying that identity. This classifies momentum compatibility only. At the two endpoints ℓ=(21±6√6)/25, take X=(k,0,m), Y=y, Z=(−m,0,k). Then −Z and −X both lie in the same vertical plane. In the background coordinates u=(T−z)/√2, v=(T+z)/√2 the incoming and required outgoing slopes are

    p = √2 m/(1+k)              r = −√2 k/ℓ.
    ω_in = ℓ(2+p²)/4 = 3/4     ω_out = ℓ(2+r²)/4 = 1.

### Construct the path without a router

In the exact metric −2 du dv + dx² + dy² + h(u)(y²−x²) du², use the same pulse in every cell. Set h(t)=(112/5)t³(1−t)³ for 0<t<1 relative to its start, zero elsewhere. This C² profile integrates to 0.16 and peaks at 0.35. Any finite train of translated pulses along this one axis is an exact vacuum background on the full coordinate space, since the transverse Hessian is trace free. It has infinite transverse extent.

Let (a,b₁,c,d) be the rows (a,b₁),(c,d) of the unit-interval transfer for x″=−h x. Capitals (A,B,C,D) denote the transfer for y″=h y. A parallel bundle at emission has unit initial displacement and zero slope variation on both axes.

    Gate at xg ── flat drift L ── pulse at x₀ ── flat coast δ ── gate at xg
      K, −Z                           0 < u < 1                   leg 1, −X

Take δ=1/20. Solve the slope equation first, then the position equation.

    x₀ = (r−dp)/c        xg = (a+δc)x₀ + (b₁+δd)p
    L = (x₀−xg)/p        period in u = L+1+δ
    Δv = (xg r−x₀ p+L p²)/2 = xg(r−p)/2.

The delay follows from 2v′=(xx′)′. The interval check proves both drifts positive. The center returns to the same transverse coordinate, ready for a new K **if the other three legs and the interaction provide it**. The SDK uses a different integrator to replay 16 links without resetting x or v. It resets the direction to −Z at each hypothesized emission.

| Endpoint | ℓ | x₀ | xg | Period in u | Δv | Maximum replay discrepancy |
|---|---:|---:|---:|---:|---:|---:|
| Lower | 0.252122 | −42.0172 | −41.5410 | 1.20134 | −142.691 | 5.7 × 10⁻⁹ |
| Upper | 1.427878 | 7.53842 | 7.20369 | 2.10314 | −4.36913 | 1.7 × 10⁻¹⁰ |

Both rays are future directed with increasing u. T decreases between the flat endpoints. Its gradient need not be timelike inside the pulse. The gates occupy distinct longitudinal positions. Identifying successive events would create a closed causal curve. This construction gives no stationary laboratory clock cycle.

### Phase, gain and the next obstruction

The eikonal is constant along a null characteristic. In a local phase convention centered at each event there is no ray phase advance. On the meridian the screen vector Y is parallel. Orthogonality and handedness take X to −Z modulo a null gauge vector. The ordered parent screen (X,Y) thus arrives as (−Z,Y) in the receiver's (Y,Z) screen. Both spin-two helicities acquire the factor −1. The ratio defining the elliptic polarization q★ survives. Multiplying by the local secular factor 1/(2iω_K) leaves a quarter-cycle phase in the positive real residual convention, before the other arms' phases. Repeated scalar phase closure is a separate requirement.

For parallel launch the local field multiplier is [(a+δc)(A+δC)]⁻¹ᐟ² ≈ 1.002900. The outgoing wavefront has nonzero curvature c/(a+δc) and C/(A+δC). The reset to a new parallel front is unproved. Wave action stays constant in a ray tube and the energy per action in the specified flat frames changes by 4/3. The background's response has been omitted. No duplication of action follows. A passive same-frequency partition into two equal tubes would leave each at most half the action if there are no other inputs. Maintaining the original mode area and duration would then require an amplitude factor of at least √2 to restore both.

### Can a nearby ray stay on course?

The other three legs are now ideal, fixed plane pumps. A transverse y slope e adds the same covector correction on the incident leg and on K. Indeed the covector in (u,v,x,y) is ℓ/√2 times ((s²+e²)/2,1,−s,−e), where s is p or r. Subtraction cancels e exactly. Thus the momentum equation allows e to pass unchanged if the interaction emits immediately at the perturbed event. This gives a test of transverse sensitivity without prescribing alignment at every step.

Write D(t) for the drift matrix with rows (1,t),(0,1). The y position and slope evolve by F=D(δ) Mᵧ D(L) with Mᵧ the y transfer through all pulses in one cell. Its determinant is one. The extra v delay over n flights telescopes to (yₙeₙ−y₀e₀)/2. This says nothing about phase changes imposed by the pumps.

| Upper endpoint, one cell | Trace of F | Larger eigenvalue modulus | y scale after one and two flights from (1,0) |
|---|---:|---:|---:|
| Original pulse | 2.340937 | 1.778742 | 1.0890, 1.5493 |
| Alternating pair | 0.261333 | 1 | 1.3436, −0.6489 |

In the first case a growing direction exists. To test whether this is inevitable, use two adjacent unit intervals with coefficients +56 and −56 in place of 112/5 in h. Use their product in flight order in the same aiming equations. Now L≈12.61138 and the period is L+2+δ. The [certificate](../results/reversal_certificate.txt) bounds the trace strictly between −2 and 2. The two eigenvalues are distinct and on the unit circle. The powers are bounded. Yet the upper left entry of F² is tr(F) F₁₁−1 < 0. Continuity forces a zero of the inherited parallel y scale during flight two. The regular ray amplitude fails there. A caustic is not a horizon.

For F with rows (α,β),(γ,η), the complex slope w=(η−α+i√(4−tr(F)²))/(2β) solves w=(γ+ηw)/(α+βw) and |α+βw|=1. The [numerical check](../experiments/transport/reversal.py) gives −0.0640031+0.0523166i. This suggests a diffraction calculation with a Gaussian transverse mode. The fixed point of a ray matrix alone gives neither a propagated nonlinear wave nor amplification.

### Let the field diffract at the focus

The scalar wave operator here is −2∂ᵤ∂ᵥ−H∂ᵥ²+∂ₓ²+∂ᵧ² with H=h(u)(y²−x²). Choose exp(−iκv), κ>0, and Y=√κ y. This conjugates the sign convention of the carrier table. The separated y factor satisfies

    i ψᵤ = −(ψ_YY + h Y² ψ)/2.

A Gaussian N exp(i w Y²/2) solves this equation when w′=h−w² and N′/N=−w/2. Put w=q′/q with q″=h q, q(0)=1. The conserved imaginary part of conjugate(q) q′ is positive, so q cannot vanish. The complex fixed point above returns the width and phase curvature exactly, including through the real-ray focus. The predicted phase of N changes by about −0.71987749 radians per cell. No gain occurs in the integrated norm.

The [independent Fourier calculation](../experiments/transport/mode.py) propagates eight cells with no reset. Split exact free diffraction in Fourier space around midpoint phase multiplication in position space. Against the Gaussian solution, the largest complex norm error falls from 0.001254 at 32 steps per pulse to 0.00001970 at 256. Doubling the grid from 512 to 1,024 points and widening the domain from 80 to 120 gives the same error to seven significant digits at 128 steps. Removing the initial quadratic phase gives 0.6954 error on the first cell. These [sampled errors](../results/axis_mode.txt) test one scalar direction at fixed null momentum. A physical gate needs both transverse dimensions, finite duration, two helicities and a new interaction.

### Finite transverse bandwidth breaks exact matching

Repeat the calculation in x about the central ray. For x″=Hₓx write x=x_c+ξ. The phase factor exp[iκ(x_c′ξ+x_c x_c′/2)] removes the motion of a center satisfying x_c″=Hₓx_c. Substitution leaves the same centered equation with reversed potential sign. The x matrix uses the opposite order of the two pulse matrices. Its Gaussian curvature is −0.04642595+0.11124108i and the envelope phase is again −0.71987749 radians per flight. The Fourier calculation in this moving frame reproduces the envelope to within 0.000020 over eight cells. This calculation carries the envelope across each nominal event without applying a physical gate. It assumes the central direction is reset at each event. In the lab field this entails a phase factor exp[iκ(p−r)(ξ+xg/2)] at each instantaneous change. There is no such component in the free wave solver.

Now include the local momentum condition with the other three inputs fixed plane waves. At fixed |kᵥ|=κ let hₓ be an x slope offset and e a y slope offset of the variable high leg. Transverse momentum requires the same offsets in K. The residual in the remaining null component has magnitude

    κ |((p+hₓ)²+e²−(r+hₓ)²−e²−p²+r²)/2| = κ |(p−r)hₓ|.

Thus **an exactly resonant finite-width channel is impossible under these fixed-pump, fixed-κ hypotheses** if every spectral component must be matched separately. Only hₓ=0 is allowed. A square-integrable transverse spectrum supported on this line vanishes almost everywhere. This statement does not exclude finite-time conversion, pump bandwidth or correlations among the incoming fields.

**Allow arbitrary incident bandwidth.** In the same flat coordinates let k=(U,V,−P,−Q), V>0, and let a fixed nonzero pump sum add (a,b,−c,−d). For k and its translate both to be null, eliminating 2UV=P²+Q² gives

    b(P²+Q²)+2aV²−2V(cP+dQ)+(2ab−c²−d²)V = 0.

The coefficients of P², V², VP and VQ cannot all vanish. A nonzero polynomial has a zero set of Lebesgue measure zero. To see this, slice along a variable in which it has positive degree. Outside the zero set of a nonzero leading coefficient, there are only finitely many roots per slice. Apply induction and Fubini on bounded boxes. Hence no nonzero L² spectrum in (V,P,Q) can match component by component. The same holds for any finite or countable set of nonzero translations by countable subadditivity. A zero pump sum is exempt and does not retune the covector. Wave packets can still radiate through a projected resonant integral or a finite interaction. This proof supplies no efficiency bound on either mechanism.

To quantify the distinction, assume a constant effective source coefficient over a centered flat interval of u length T. Integrating exp(i Δu) for mismatch Δ and dividing by T gives sinc(ΔT/2), where sinc(z)=sin(z)/z. This is a diagnostic for coherent buildup. The coefficient and duration are prescribed. For the x Gaussian, scaled Fourier momentum has variance |w|²/(2 Im w). Multiplying its standard deviation by √κ |p−r| gives RMS mismatch 24.98515 at κ=2π × 1024 ℓ/√2. Weighting by incident spectral intensity gives relative complex errors 0.01774 at T=0.02 and 0.10251 at T=0.05 against unit response. A short interval also reduces the unnormalized central buildup in direct proportion to T. The script compares Gaussian spectral quadrature with the time-domain Gaussian characteristic function. No absolute gain follows from the normalized response.

## A second experiment with opposite background axes

Keep the original parent K along −z. Now use the single first pulse above for u<1. For u>1 interchange u and v and use +h(v−V)(x²−y²)dv² as the wave term. **Delete u=1, v≥V.** On the remaining part of u=1 the metric matches to order two. Each side is Ricci flat. No addition of overlapping nonparallel metrics is being assumed.

At u=0, v=0 launch with slope zero. An incident plane front labeled by two transverse points x₀ and −x₀ carries the same phase there. For the positive final slope choose

    p=2/√3     x₀=p/c     x₁=a x₀     v₁=x₁ p/2
    q=2/p=√3   r=√2       x₂=(r−Dq)/C      V=x₂/q.

The first pulse gives slope p, frequency 5/4 and ℓ=3/2. Switching the independent coordinate to v gives q by the null condition. The new conserved momentum is 2(5/4)−3/2=1. Drift for g=V−v₁ to the second pulse. Since x₁=qv₁ this gives x₂=qV. The second x equation is now defocusing. It yields slope r and frequency 1. The other ray negates all transverse positions and slopes. At the two stationary receivers after the same coast δ,

    x₃=A x₂+Bq     xf=x₃+δr     vf=V+1+δ
    uf=1+g q²/2+(x₃r−x₂q)/2+δr²/2.

The rays have (uf,vf)≈(6.00824,−0.57740) and xf≈∓1.18184. Each supplies a different high slot at a different point. They are spacelike separated in the final flat portion. The handed screens (x,y) arrive as (±z,y) for directions ±x, giving the same spin-two sign change relative to (y,∓z). This calculation transports the leading polarization only.

### A direct causal counterexample

The missing boundary matters even though both rays pass through regular points. For either receiver take 0<s≤1 and set

    v=V+(1+δ)s     u=1+(uf−1)s     x=xf     y=0.

The squared tangent norm is bounded above by −2(uf−1)(1+δ)+0.35 xf²(1+δ)² < 0. This timelike curve is past inextendible at the deleted edge. It never reaches the parent side. **Neither receiver is determined by initial data on that side alone.** On axis a causal diamond joining (1−ε,V−ε) to (1+ε,V+ε) contains (1,V−ε/n) for n≥2 without a limit in the domain. Global hyperbolicity fails. A direct C² fill in these coordinates would conflict with the jump in the vxvx curvature component for V<v<V+1. This leaves open different initial data for interacting, localized pulses.

### Beam width and timing

At fixed first exit u, δv₁=p δx₁. Changing to a fixed v cut flips the x displacement since 1−qp=−1. Differentiating the full slope change 2s/|s|² flips the x derivative too. In the reflected basis the displacement and its rate are (a,A) and w=(q/p)(c,C). At second entry they become M=(a,A)+g w and w. At reception the two scales are

    Xf=(A+δC) Mₓ + (B+δD) wₓ
    Yf=(a+δc) Mᵧ + (b₁+δd) wᵧ.

The transverse area factor is Xf Yf. The parallel-frame gain lies between 1.88891 and 1.88892. Conserved action gives unit gain in integrated action, and the central frequency again changes by 4/3 overall. A flat continuation reaches a caustic after about 0.836 more units of v.

Change the launch x by a factor λ near 1 with v₀ fixed at zero. Then p scales by λ, q by 1/λ and x₂, xf and r by 1/λ. The second momentum scales by λ². The final frequency is (1+λ²)/2. A 5% outward displacement gives 1.05125. Even the frequency alone fails a 4% budget.

For a clock displaced in proper time t at fixed receiver position, put u=uf+t/√2 and j=δ+t/√2. Invert the last transfer using unit determinant. Eliminating the intermediate delay gives

    s=2(u−1+a/c)/xf       q=(A+jC)s−C xf
    x₂=D xf−(B+jD)s       v₀=V−x₂/q.

Recompute the scales using p=2/q, g=V−v₀−a p²/(2c) and coast j. Use ζ=1.5 v₀/√2. Compare the complex **strain** G(t) F(ζ) with G(0) F(t) using the [compact cosine packet](Conversion.md) at 1,024 cycles per time unit. This observable differs from the earlier curvature trace. No time or phase fitting. The norm is the sampled Euclidean error divided by the reference norm over |t|≤N/1024. The packet is assumed wide enough transversely to cover the contributing launches. Independent forward integration reproduced the inverse clock positions to within 6 × 10⁻¹⁰.

| Cycles | Nominal | Second strength −10 ppm | Second strength +10 ppm |
|---|---:|---:|---:|
| 8 | 0.175% | 1.577% | 1.371% |
| 16 | 0.694% | 1.958% | 1.186% |
| 32 | 2.768% | 3.827% | 2.225% |
| 64 | 11.021% | 11.950% | 10.216% |

### Physical scale of both examples

Choose a 600 Hz parent and 800 Hz high slot. One time unit is 1.28 s and one length unit is 383,734 km. The free wavelengths are 500 and 375 km. Peak coordinate curvature is 0.35 divided by the squared length unit, about 2.38 × 10⁻¹⁸ m⁻² for the single and reversed settings. The alternating pair peaks at 0.875 in scaled units, or 5.94 × 10⁻¹⁸ m⁻². The upper train repeats after 2.69 s in the length-scaled null coordinate u. The reversed example needs launch patches 5.62 million km apart and a receiver separation of 907,000 km. Even the 16-cycle clock window samples a launch range of about 57,900 km in x. No finite aperture in y is specified. A Gaussian beam of waist w would have flat-space diffraction length πw²/λ, which alone cannot control diffraction through this geometry.

For illustration a single 600 Hz plus strain with sinusoidal peak 10⁻²¹ has mean weak-wave flux c³(2πf)²h²/(32πG) ≈ 0.057 W/m². No required incident strain, source mass or finite pump power follows from these ratios. Infinite plane fronts cannot be costed as finite sources. The missing steps include localized emission, background depletion, history flux and collapse checks. A relative phase error of 0.04 rad at 800 Hz is about 8 µs. It would exhaust almost the full 4% complex error allowance on its own.

## Evidence and reproduction

[Lean](../formal/Reversal.lean) verifies the momentum equations, common-value bound, endpoint polynomial, frequency arithmetic, clock elimination and electronic equilibrium identity. The geometry, polarization and causal argument are analytic. The [rational interval program](../experiments/transport/reversal_certificate.py) encloses slab entries by Volterra iteration. For initial 1 or t each jth correction is bounded on [0,1] by 1/(2j)! and its derivative by 1/(2j−1)! since |h|≤1. Twice the first omitted derivative majorant bounds both tails. Integer output bounds are rounded outwards.

For a first focusing solution initially 1 with zero slope, before a first zero the integral equation gives a lower bound 1−∫(1−t)h(t)dt=0.92. A defocusing solution stays at least 1. In the second pulse the x scale stays above its entry tangent until any zero, and the certificate checks the tangent through the coast. The focusing y scale starts with positive value and rate. Before any zero it lies below its increasing tangent, hence above 0.92 times that tangent by the same integral bound. Positive endpoint scales check the flat coast. These arguments exclude an intervening caustic on the chosen bundles. They say nothing about trapped surfaces. Waveform errors and replay residuals are numerical observations.

~~~sh
python3 experiments/transport/reversal_certificate.py
python3 experiments/transport/reversal.py
python3 experiments/transport/mode.py
python3 -m unittest discover -s tests -p test_reversal.py
lean formal/Reversal.lean
~~~

[Open dependencies and next tests](Program.md)
