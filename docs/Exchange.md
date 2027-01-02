# Two waves share a pump. Where else can the energy go?

**A third interaction couples the two intended outputs.** In this geometry the coupling cannot be switched off for every polarization by tuning the pumps. A reduced nonlinear model can still restore two magnitudes with unequal pumps. It also transports phase errors without attenuation. A gravitational logic cell needs a physical mode transfer and a complete signal code.

[Change the pumps and seed](../examples/reference.html) · [Exact coefficients and trajectories](../results/exchange.txt) · [Certified amplitude bounds](../results/exchange_bounds.txt) · [Reproduce](Reproduction.md)

## Which interactions are present?

Give every carrier unit frequency. The spatial directions in the table are divided by 85. Lowercase s,t,u below denote scattering invariants.

| Mode | Spatial numerator | Role at entry |
|---|---|---|
| S | 51, 68, 0 | Shared pump |
| D | 51, 0, 68 | Signal |
| H₁ | −51, 0, 68 | Pump for arm one |
| R₁ | −51, 68, 0 | Empty |
| H₂ | 45, −72, −4 | Pump for arm two |
| R₂ | 45, −4, −72 | Empty |

    S + H₁ = D + R₁
    S + H₂ = D + R₂
    ────────────────── subtract
    H₁ + R₂ = H₂ + R₁

These are four-momentum equations. The subtraction holds in any geometry with both matches. The [exact enumeration](../experiments/resonance/exchange.py) checks every sum nᵢ+nⱼ−nₖ at these centers. Apart from forward permutations the only resonant quartets are the three displayed. For the others, the squared norm differs from one by at least 72/425. This gap is a center calculation. It gives no control of repeated-label phase shifts or long-time effects in packets.

Use e = x̂ − nₓ(n+ẑ)/(1+n_z), f = n×e, and helicity tensor (e±if)⊗(e±if)/2 with zero time components. For a+b → c+d, negate outgoing four-vectors and conjugate their polarizations. The [harmonic Einstein recursion](Cubic.md) constructs the mixed source for three legs and contracts it with the remaining leg. The rational calculation checks the equivalent Ricci contraction, all 16 sign choices per interaction and all four choices of omitted leg for positive physical helicities. With

    s = 4−|nₐ+n_b|²,   t = |nₐ−n_c|²,   u = |nₐ−n_d|²,   s = t+u,

the contraction vanishes unless the incident and outgoing helicity sums agree. For the tested vertices its nonzero modulus is M = s³/(4tu) for equal incident helicities. For mixed incidence it is A = t³/(4su) if a,c differ in helicity and B = u³/(4st) otherwise. Ten pure assignments admit both desired vertices. Subtracting their helicity equations forces the exchange selection rule in every case.

## Can coherent polarization eliminate exchange?

Fix unit complex polarization vectors x,y for H₁,H₂. Contract those legs with x and the conjugate of y. Let T map R₂ polarization to R₁. For this exchange M = 297754/65025, A = 373248/382925 and B = 578/11925. We claim

    min ‖T‖₂ = A ≈ 0.974729

in the local tensor convention. This is an operator norm, the maximum response over unit inputs. A selected input can be dark.

Write P = |x₊y₊|²+|x₋y₋|². The two diagonal entries of T form a vector obtained from the two same-sign products (with y conjugated) by a matrix of diagonal moduli M and off-diagonal moduli B. The reverse triangle inequality gives squared norm at least (M−B)²P. The two off-diagonal entries have magnitudes A times the cross-product magnitudes. The squares of the cross products sum to 1−P. The smaller is at most their geometric mean, at most P/2 by the equality of the two products and arithmetic–geometric mean.

The largest diagonal entry and the largest off-diagonal entry share a row or column. Hence

    ‖T‖₂² ≥ (M−B)² P/2 + A²(1−3P/2) ≥ A²

since (M−B)² > 3A². Opposite pure pump helicities give a rank-one matrix attaining equality. A scan of 4,096 coherent pairs has minimum 1.14704. The exact extremizer matters more than this scan. The bound concerns a local interaction with overlapping modes. Separate regions need not have the same exchange.

## A conditional dynamical experiment

Keep the three distinct quartets, take all physical helicities positive, divide their complex contractions by 4913/1800 and denote the results by c₁,c₂,c₃ in displayed order. Assume canonical mode amplitudes and scaled time. The [SDK](../gravity_computer/exchange.py) integrates

    H = 2 Re Σ cⱼ zₐ z_b conj(z_c z_d),        i z′ = ∂H/∂conj(z).

The truncation omits forward terms, other polarizations, detuning, transport and the stress of a finite background. Exact local tensor coefficients alone do not derive this truncation from a global Einstein solution.

Hold S,H₁,H₂ fixed. Define gⱼ = cⱼ S Hⱼ for j = 1,2 and L = c₃ H₁ conj(H₂). The linear generator in order (conj D,R₁,R₂) for i z′ is

    [  0   −conj(g₁)  −conj(g₂) ]
    [  g₁      0          L     ]
    [  g₂    conj(L)      0     ].

Its characteristic polynomial is t³+pt+2q with p = |g₁|²+|g₂|²−|L|² and q = Re(conj(g₁)Lg₂). The pump phases cancel in q. An exponentially growing mode exists exactly when p³+27q² > 0. At equality polynomial growth may occur. With S = 1 and H₁ = H₂ = r > 0 divide by r⁶ to obtain (2−Cr²)³+Fr², C = |c₃|², F = 27 Re(conj(c₁)c₃c₂)². Above Cr² = 2 the ratio (Cr²−2)³/r² rises strictly from zero. Rational bisection gives the unique crossing at r ≈ 1.1717819986. At r = 1 and time one a unit linear seed gives amplitudes 0.243 and 1.643. Artificially deleting exchange gives 1.368 on both arms.

## Let the pumps deplete

For each quartet one action current moves equal amounts out of a,b and into c,d, as follows by differentiating |z|². Thus the invariants include

    |S|² + |D|²,     |Hⱼ|² + |Rⱼ|²,     |S|² + |R₁|² + |R₂|².

With empty outputs, total pump loss equals twice the new output action. The other half of that loss goes into D. Use initial magnitudes (S,H₁,H₂) = (1,8.005493439335382,0.7), D = 0.68 and duration 0.2078489890999059. Both output magnitudes land within 4.2×10⁻¹¹ of 0.68. The two outputs together carry 0.9248 units, D retains 1.3872 and pumps lose 1.8496 to displayed precision. The initial pumps carry about 65.58 units. At 900 Hz an action unit J₀ would correspond to 2π·900 J₀ in joules for J₀ in J s. No packet normalization, strain, overlap duration in seconds or power has been derived. The number 0.68 is a mode amplitude.

**Certified interval.** For real D in [0.646,0.714], each output stays within 0.022460 and 0.013165 respectively of the nominal magnitude. The [integer disk proof](../experiments/resonance/exchange_bounds.py) covers the interval by four disks of radius 0.0085 and evaluates the center separately. It advances both state and real seed derivative by 64 Taylor steps of order 21. Each product encloses center roundoff plus the two linear radius terms and their product. The lattice has spacing 10⁻³⁰. Three extra units cover two coordinate floors and the radius floor.

For the true real-time solutions the action invariants imply component bounds b = (1.25,1.25,8.1,1,0.7,0.7) in table order. In particular the R₁ bound uses the shared action. For each term in the derivative of component i multiply the other three bounds and divide by bᵢ. The largest coefficient sum after including |cⱼ| is at most 19.32417. Treat conjugate variables independently for time continuation. The normalized Taylor series is majorized coefficientwise by y = (1−40t)⁻¹ᐟ² from y′ = 20y³. The normalized tangent starts each step below 100 as checked by the code and is majorized by 100y³. Both majorants are below 1200 at 0.02. Add 9·1200·(50Δt)²²/(1−50Δt) to each physical-coordinate radius for the discarded tail. The tangent norms are below 0.660587 and 0.387202. Integrating from 0.68 gives the claimed widths. Using the loose rate bound 20 on both outputs permits a duration error of 0.0005 in scaled time within the original ±0.034 allowance.

## Where repeated use breaks

A fixed phase choice for H₁,H₂ of approximately 2.16464339 and 1.04185392 rad aligns the nominal outputs for real S,D. Rotating D by φ multiplies both outputs by exp(−iφ). Rotating Hⱼ by β rotates Rⱼ by β. Substitution verifies both symmetries including exchange. The amplitude certificate therefore extends to arbitrary input phase. Angular error has unit transfer magnitude.

The numerical tree assumes lossless relabeling of each output into a fresh D and three fresh pumps per cell. After six levels and 63 cells, peak magnitude error from the low endpoint drops from 0.034 to 0.000210 across 64 outputs. The [data](../results/exchange.txt) include a 30-stage path where alternating 0.01 rad pump errors produce 0.30 rad phase error at nominal magnitude. No phase reference is regenerated. The experiment checks one nonzero amplitude band. It supplies neither a second stable bit nor NAND, physical routes or loaded child gates.

The [detuning calculation](Detuning.md) tests prescribed diagonal shifts and finite overlap. Deriving them from a common finite gravitational source is open. Compare the [linear action bound](Action.md) and [finite packet calculation](FinitePackets.md). The [Lean file](../formal/Reference.lean) verifies algebraic identities for the mechanical and wave models. It does not certify truncation, the integration program or a gravitational device.
