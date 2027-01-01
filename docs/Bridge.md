# What does amplification cost between two quartic gates?

**Vacuum I’s choice of scales requires more than 7.31 × 10²⁶ S bridges per receiving terminal.** This is a necessary count for that particular construction. It imposes no lower bound on every possible gravitational gate.

In a smaller arithmetic example that relaxes the scale hierarchy, the minimum is 146,067 bridges per receiving terminal. A schedule with additional timing room uses 250,000. One destination has four terminals with separate final chains. Sending one scalar answer to two destinations therefore uses two million bridges in those eight chains, before counting the shared part of the graph.

This calculation tests a subset of the requests in OpenAI's *Vacuum gravitational collapse I*. It establishes consistency of the powers of the frequency scale and the integer clocks. A vacuum metric realizing the requests, calibrated optical coefficients, and the error on a full transmitted spectrum remain separate requirements.

[Bridge SDK](../gravity_computer/bridge.py) · [Path layout](Arms.md) · [Lean](../formal/Bridge.lean) · [Example](../examples/bridge.py) · [Checks](../tests/test_bridge.py) · [Exact output](../results/bridge.txt)

## Derive the amplifier requirement

Use the variables of [Cc3.1–2][gain]. The small parameter is h, the high frequency is of order 1/h and L = log(1/h). An amplitude of order hᵃ in these rescaled variables has exponent a. A *decrease* in this exponent means amplification. The logic terminal exponent is a = 0.244 S. Four such inputs and a cost h² at emission give the nominal exponent 4a+2. Since there is one fewer intermediate link than bridge, the entrance exponent used with the per-bridge overlap convention is

    ι = 1/D,     a_G = 4a+2−2ι,     Δ = a_G−a = 0.732 S+2−2ι.

At each bridge the nominal duration is tL and the transverse rate is λ. The three powers multiplying the incident amplitude are h^(−t) from shrinking, h^(λt−1) from diffraction, and h^(2ι) from link overlap. The last two are losses. The net factor has order h^(−g), with

    f = λt−1,    g = t−f−2ι,    0 ≤ 2g ≤ t,
    0.4 ≤ Λt ≤ 2,    Λ ≤ λ ≤ 2Λ,    f ≥ 0.1/Λ.

A wire consists of a front that can branch and merge, followed by a private chain for each receiving terminal. Every front bridge has g = 0. For the terminal to regain the logic exponent the private gains must add up to Δ. An extra path in the front cannot replace a missing terminal gain. Finite coefficients and destructive interference can affect actual amplitudes even when these powers match. These are field exponents in the manuscript's variables and do not specify a radiated energy gain.

## A minimum for heterogeneous chains

The identity 1−2ι = (λ−1)t + g implies

    1−2ι ≥ (Λ−1) 2g + g = (2Λ−1)g.

Sum over any chain, including chains with different durations and rates. If its total gain is Δ, then

    number of bridges ≥ n₀ = ceil[(2Λ−1)Δ/(1−2ι)],
    total duration ≥ 2Δ L.

These bounds are attained together for the displayed gain and length inequalities. Take integer S ≥ 8, integer Λ ≥ 2, and even D ≥ 100Λ. Write x = (2Λ−1)Δ/(1−2ι). It exceeds one, so x ≤ n₀ ≤ 2x. On all n₀ bridges choose

    g = Δ/n₀,     t = 2g,     λ = (1−2ι)/t + 1/2.

Indeed Λ ≤ λ ≤ 2Λ−1/2. Also (1−2ι)/(2Λ−1) ≤ t ≤ 2(1−2ι)/(2Λ−1), which gives the duration inequalities. Then f = t/2−2ι ≥ 0.1/Λ. The gain is exact and 2Δ ≤ 2S leaves at least 2S units of L for the front in a dependency of duration 4SL. This minimum concerns the inequalities in [Cc3.2][gain] alone. It does not minimize the size of a physical circuit.

## What the full hierarchy implies

[Vacuum I, Cc2.1][hierarchy] fixes η = 10⁻²⁶ and orders α ≪ η, δ = α/5, 1/Λ ≪ δ. Even replacing every separation by a strict inequality gives

    1/Λ < α/5 < 2 × 10⁻²⁷,     hence     2Λ > 10²⁷.

Because Δ/(1−2ι) > 0.732 S + 2, a single private chain then needs

    n > (10²⁷−1)(0.732 S+2).

[Vacuum IV, Convention 2.2][order] uses P > 1000. Its [crossing window][clock] requires NP/L ≤ 10/Λ. For a positive integer delay N this forces

    L ≥ NPΛ/10 > 5 × 10²⁸,     hence     h < exp(−5 × 10²⁸).

The [Lean theorem `hierarchy`](../formal/Bridge.lean) checks all three inequalities after clearing denominators. It takes the scale ordering and clock window as hypotheses. The count comes from combining choices across the manuscripts. Both h and the clock use rescaled coordinates. The calculation gives neither a laboratory wavelength nor a claim that other designs must use so many components. A direct simulation resolving the prescribed graph would need at least this many bridges even before taking account of masks, controls and other chains.

## A clock shared by the direct and delayed routes

To fit the narrower band of [Cc5.2][timing], use a common duration and two rates. The program chooses

    n = ceil(5SΛ/2),    t = 2S/n,    g = Δ/n,
    λ_front = (1+t−2ι)/t,      λ_chain = (1+t−g−2ι)/t.

Now 0.7 ≤ Λt ≤ 0.8. The front gain is zero. The chain gain is Δ/n ≤ S/n = t/2. The SDK checks the rate, diffraction and length inequalities by rational arithmetic. The extra condition Δ < 0.74 S used for slack in [Cc5.2][timing] holds at S ≥ 250. The SDK also accepts smaller examples where only the capacity Δ ≤ S is required.

One layer takes 4SL. For an edge spanning d layers, allocate (2d−1)n front bridges, then n on the private chain. All edges entering the same terminal finish on the same chain. Private padding in the front absorbs the difference between routes. For instance, the direct term carrying T from layer 2 to 4 takes 3n+n bridges. The route through the quartic at layer 3 takes (n+n)+(n+n). They meet at the same layer.

Let P be the trial period. Put the integer clock at cut j equal to floor(j tL/P) on the common grid. Per-bridge cycle counts are consecutive differences of these floors. They are positive if tL/P ≥ 1. Each count N differs from tL/P by less than one and NP/L lies between t/2 and 2t. This fits the window [1/(10Λ),10/Λ] of [Vacuum IV, §6.8.2][clock]. All paths agree at a common merge since they have the same absolute cut index there. Use differences of absolute clock readings across successive layers, since rounding each whole layer separately can accumulate error. The construction addresses a finite computation. It gives no within-cycle phase match or recurrent geometry.

## A compressed example at large scale

The [example program](../examples/bridge.py) tests a point satisfying all the displayed scale and clock inequalities used by the hierarchy theorem. Take α = 2/(2 × 10⁴⁰+1), S = 10⁹⁰⁰, Λ = 10⁶⁰, D = 10⁸⁰, P = 2,000 and L/P = 1.25 × 10⁹⁰. Then 1/α is a half-integer, Λα > 5 and α < 10⁻²⁶. Exact rational arithmetic gives n = 2.5 × 10⁹⁶⁰ bridges per chain, N = 10³⁰ cycles per bridge and 5 × 10⁹⁹⁰ cycles per dependency layer. An eight-layer schedule takes 4 × 10⁹⁹¹ cycles. The SDK stores counts and rates without allocating the graph. The example leaves open all unspecified separation thresholds, intermediate aperture choices and the existence of a corresponding metric with that period.

## A smaller arithmetic example

Set S = 1,000, Λ = 100, D = 1,000,000, P = 2,000 and L/P = 20,000,000. The resulting a is 244, a_G is 977.999998, and Δ is 733.999998. These trial values test just the bridge relations. The example violates the hierarchy in [Cc2][hierarchy] and even the rate lower bound Λ ≥ 10¹² in [Convention 2.2][order].

| Quantity | Front bridge | Private bridge |
|---|---:|---:|
| t | 0.008 | 0.008 |
| λ | 125.99975 | 125.632750001 |
| f | 0.007998 | 0.005062000008 |
| g | 0 | 0.002935999992 |
| Integer N | 160,000 | 160,000 |

Each ordinary edge uses 500,000 passages and 80 billion cycles. The direct term bypassing one quartet uses 1,000,000 passages and 160 billion cycles. These counts are chamber periods. No conversion to laboratory time has been assumed.

In the [seven-quartet rule](Arms.md) let m count the delay terms of the final trigonometric polynomial. The state gates feed two monomial gates through eight paths. Those two gates feed a quartet through eight paths, and it feeds another through four. The last two quartets each supply 8m paths to the two destinations, four terminals per destination. The direct 8m paths each need two extra blocks of n front passages. Counting a shared front bridge once per logical path that visits it gives (20+32m)n front visits. Polarizer subpaths are internal to the controls and are excluded from this count. The number of distinct front bridges depends on the layout.

| Scope | Receiving terminals | Private bridges at the scheduled n | Clock to the last layer |
|---|---:|---:|---:|
| One four-arm destination alone | 4 | 1,000,000 | Depends on source |
| Both destination gates alone | 8 | 2,000,000 | Depends on source |
| One NAND update, including both destinations | 24 | 6,000,000 | 320 billion cycles |
| One parent and two downstream NANDs | 72 | 18,000,000 | 640 billion cycles |

The counts exclude external preparation and gates after the exit terminals. Each of the 24 receiving terminals shares a chain among its own incoming summands. Each needs its own train of consecutive masks. An n-bridge chain has n−1 internal links, giving room for up to 249,999 such masks before clear links are reserved. [Cm2.1][mask] fixes the minimum count from the base and desired precision before choosing S. It supplies no numerical minimum for this example. The SDK tests whether a specified train fits the link budget. [Vi1.2][update] specifies intermediate and final apertures separately. This calculation does not establish that a requested mask and lift cutoff reach any accuracy at finite h.

## How precisely must a summand be set?

At one spectral sample, suppose the calibrated path coefficient acquires a factor exp(x+iθ), with |x| ≤ u < 1 and |θ| ≤ v radians. An error δ in total gain exponent contributes Lδ to x. For an intended delay shifted by Δτ at angular frequency ω, the phase contribution has magnitude |ω Δτ|. Separate the difference from unity into the radial change and the unit-circle chord. The exponential series and |exp(iθ)−1| ≤ |θ| give

    |exp(x+iθ)−1| ≤ exp(u)−1+v ≤ u/(1−u)+v.

As an illustrative design allowance take u = v = 4 × 10⁻⁷. This bounds the multiplier error below 8.01 × 10⁻⁷ per logical path. At trial P = 2,000, hence L = 40,000,000,000, an equal division among all 500,000 ordinary passages allows 2 × 10⁻²³ exponent error and 8 × 10⁻¹³ radians apiece if errors can add coherently. The longer bypass halves both allowances. These are sufficient budgets under the scalar multiplier hypothesis. Shared errors are allowed. There is no assertion that physical bridge coefficients obey this law or that this degree of precision is necessary.

Passing the path bound to the [arm error calculation](Arms.md) covers the **single sample** with one constant final term and the specified 4% data and 0.1% reference errors. The terminal error is then at most 0.027693785. A superposition of many delayed terms, mask convolution and tensor remainders require their own bounds. Even a term of size O(h^(0.8ι)) in [Co2.2][co] has an unspecified constant. At the trial L the power alone is exp(−32,000). Matching the exponent budget does not measure this constant.

## Reproduction

~~~python
from fractions import Fraction as Q
from gravity_computer.bridge import hierarchy_floor, plan, relative_error
from gravity_computer.arms import arm_bound

p = plan(1000, 100, 10**6)
assert hierarchy_floor(1000) == (10**27-1)*734+1
assert p.minimum == 146067 and p.n == 250000
assert p.path(2) == (750000, 250000)
assert p.clock(20_000_000, 2) == ((160000, 1000000),)
assert p.cost(modes=1, fork=True).private_bridges == 18_000_000
u = Q(4, 10**7)
assert arm_bound(relative_error(u, u)).worst <= Q(27693785, 10**9)
~~~

Run `python3 -m examples.bridge`, `python3 -m unittest tests.test_bridge` and `lean formal/Bridge.lean`. Lean proves the per-bridge and chain lower bounds, conditional scheduling identities, counting identities and integer fixture comparisons. The general attaining construction, clock rounding and exponential estimate are proved above. The Python checker evaluates exact finite examples.

[gain]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12627-L12645
[timing]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12728-L12746
[hierarchy]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12567-L12605
[mask]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15491-L15512
[update]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17903-L17917
[co]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15943-L15962
[clock]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L4194-L4218

[order]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L833-L856
