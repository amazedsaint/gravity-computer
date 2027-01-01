# Can tuning closer to collapse compensate for weaker bits?

**Conditional limit.** Suppose a pump of bounded nominal strength must restore a signed NAND by a fixed deadline for every setting within a fixed, nonzero fractional uncertainty. If every possible positive-width range includes a regular response or a persistent failure as specified below, and small pumps are uniformly regular, **restoration fails for all sufficiently weak inputs**. The nominal strength may be retuned at every input scale. No single critical threshold, monotonicity or common derivative bound across strong pumps is required.

This statement concerns scaling the input amplitude towards zero. It leaves open an operating point at a fixed nonzero amplitude. It also leaves open whether the hypotheses hold for the strong-field vacuum families in the [experiments](Delayed.md).

## What has to survive the uncertainty

Fix the signs, shapes, relative timing and receiver protocol. The two data amplitudes are u and v. Include the initial constraint solve, subsequent evolution and any downstream nonlinear processing in the output F(u,v,q) at actual pump strength q. A single output port suffices. Its value can be a vector, a waveform over a bounded time interval or a scalar. Use an output norm in physical units, with fixed calibration across the four words.

At scale ε > 0 put Xₐᵦ = F(aε,bε,q), for a,b = ±1. Let W be the unit target waveform, common to the four words. The NAND sign is Yₐᵦ = (−1 − a − b + ab)/2. Assume clean words must satisfy

    ‖Xₐᵦ − ε Yₐᵦ W‖ ≤ τ ε,       τ < 1/2.

This is necessary even if launch errors must also be tolerated. A common background can be added to all targets without affecting the following argument. The mixed contrast obeys

    M = (X₊₊ − X₊₋ − X₋₊ + X₋₋)/4,
    ‖M − εW/2‖ ≤ τε,              ‖M‖ ≥ κ ε,       κ = 1/2 − τ.

For τ = 0.064 this requires κ = 0.436. A target whose norm is bounded below by a fixed multiple of ε gives the corresponding rescaled inequality. Comparing to a shrinking target in a norm that hides its amplitude would change the problem.

The [fixed-background calculation](../paper/GravityComputer.pdf) in Section 28 gives the opposite estimate at a regular q. If F is differentiable in the pair (u,v) at (0,0), its constant and linear terms cancel, leaving M = o(ε). If the mixed derivative is continuous and bounded in norm by C over the input square, then

    M = ¼ ∫ from −ε to ε ∫ from −ε to ε ∂ᵤ∂ᵥ F(u,v,q) du dv,
    ‖M‖ ≤ C ε².

The same cancellation applies to nonlinear receivers. For a measured field X followed by a map f, the mixed derivative of f(X) is Df(X) Xᵤᵥ + D²f(X)[Xᵤ,Xᵥ]. Bounded derivatives of the incident field and receiver in the chosen spaces suffice. The estimate would require additional justification for an ideal discontinuous threshold, a singular time alignment or a readout whose gain grows with 1/ε.

## The retuning argument

Let 0 < ρ < 1 be fixed. For nominal p in [0,P] the device must work throughout

    I(p) = [(1−ρ)p, (1+ρ)p].

Assume the physical family is defined on this actual range through (1+ρ)P. A forbidden setting counts as a failure. No clipping or feedback is presumed. The following two hypotheses suffice.

1. **Positive settings.** In the interior of every I(p) with p > 0 there is at least one fixed q at which either the response is differentiable in the two inputs at zero, or the device fails some necessary condition for all sufficiently small ε. It suffices that such points are dense. A strict trapped surface persisting under the four small data perturbations is one example of failure for a design requiring regular operation without trapping.
2. **Small settings.** For some q₀ > 0 the clean mixed response at all 0 ≤ q ≤ q₀ where the device otherwise qualifies satisfies ‖M‖ ≤ ε ω(ε), with ω(ε) → 0 uniformly. Joint continuous differentiability in a neighborhood of the vacuum suffices, as does a uniform bound on the mixed derivative there.

**Proof.** Suppose there are successful εⱼ → 0 with nominal pⱼ. Pass to a subsequence with pⱼ → p∞ in [0,P]. If p∞ = 0, the entire interval eventually lies in [0,q₀], contradicting the second hypothesis and the lower bound κ εⱼ. If p∞ > 0, choose the fixed q in the first hypothesis strictly inside I(p∞). Both endpoints vary continuously with p, so q belongs to every I(pⱼ) in a tail of the subsequence. At that same q the mixed response is eventually too small or a necessary condition fails. This contradicts success everywhere in each interval. ∎

The key point is that the pump strength selected in the proof stays fixed even if the nominal settings chase increasingly narrow regions of large response. The argument permits arbitrarily large derivatives elsewhere. Testing only the nominal value and two endpoints does not test the assumption of success **throughout** the interval.

### A finite way to rule out a whole scan

Each fixed actual q > 0 excludes the nominal settings in the open interval

    q/(1+ρ) < p < q/(1−ρ)

below its own failure cutoff. For example, if the bound C ε² applies for ε ≤ r at that q and C > 0, any ε < min(r,κ/C) fails. The small-pump hypothesis supplies an interval at zero and its own cutoff. The open intervals cover the compact nominal range, so finitely many suffice. Their minimum cutoff works for the entire range.

This gives a different use for the [operating interval arithmetic](OperatingWindow.md). One can cover the nominal range using only rigorously excluded points. Adjacent positive test strengths in increasing order give overlapping open exclusion intervals when their ratio is less than (1+ρ)/(1−ρ), about 1.02020 at ρ = 1%. Check coverage at both ends separately. A simulation stopping early or a finite set of small measured contrasts cannot supply a rigorous weak-input cutoff.

## How quickly would pump precision have to improve?

Consider one dimensionless critical strength q★ > 0. Suppose actual q ≥ q★ fails. Below it write d = q★ − q. Assume the local derivative bound is at most C₀ d^(−β) and is valid throughout the input square at least up to ε = r₀ d^γ, where C₀, r₀, β and γ are positive. The constants must be supplied by analysis or suitable enclosures. This is a model for a shrinking radius of regularity as well as a growing response.

If ε ≤ r₀ d^γ, success requires κ ε ≤ C₀ d^(−β) ε². If the radius condition fails, d is already small. Combining the two cases gives the necessary width

    0 < d ≤ w(ε) = max((C₀ ε/κ)^(1/β), (ε/r₀)^(1/γ)).

When w < q★, the admissible range is contained in [q★−w, q★). Requiring the lower and upper extremes of I(p) to fit forces

    ρ < w / (2q★ − w).

For example, take q★ = C₀ = r₀ = 1, β = 2, γ = 1, τ = 0.064 and ε = 0.0001. Then w ≈ 0.015145 and ρ must be below 0.007631. A 1% tolerance is incompatible with those illustrative bounds. These exponents describe sensitivity of a specific child observable. A power law for peak curvature or black-hole mass would not supply them.

## Where the conclusion can fail

**Zero pump requires care.** Differentiability only at the single point (u,v,q) = (0,0,0) allows a remainder o(|u|+|v|+q), too large when q greatly exceeds ε. Here is an abstract counterexample. Let h be a smooth odd function bounded by one and equal to the sign on |z| ≥ 0.85. Use the NAND polynomial Y above and define

    F(u,v,q) = q² Y(h(u/q²),h(v/q²)) for q > 0,
    F(u,v,0) = 0.

Each fixed q gives a smooth input map. Since |F| ≤ q², the joint derivative at the origin exists and is zero. But choosing p = √ε works even with ±1% pump uncertainty and ±10% data-amplitude errors. The smallest scaled input magnitude is 0.9/1.01² > 0.85. Both signs are exact and the relative output error is at most 0.0201. The derivatives lack the required uniformity. This example describes a mathematical response map with no proposed gravitational implementation.

**Several controls and modes.** Let z range over a compact set of designs, including selectable geometries, mode mixtures, deadlines and receiver parameters. For each design let η describe disturbances in a fixed allowed set. A sufficient replacement hypothesis is that for each limiting z there is some allowed disturbance η and a neighborhood of z on which the disturbed experiment fails for every sufficiently small ε, uniformly over the neighborhood. For example, a continuous actuator map into a regular neighborhood with a uniform input expansion, or into a strict failure region, gives this property. Finitely many such neighborhoods cover the design set. With full-dimensional errors one may use an interior point of each uncertainty box. If errors move all pumps together along a curve, the point has to be accessible along that curve. Density in the surrounding space alone does not suffice. A bound on total energy by itself gives no compactness in a topology controlling derivatives of arbitrarily narrow pulses.

**Random settings.** For a fixed design one can weaken the success requirement to high probability under additional hypotheses. Suppose the set of unclassified actual q has measure zero, and the success sets are measurable. Their indicators then tend pointwise to zero almost everywhere. On a finite pump range their lengths tend to zero by dominated convergence. Uniform random jitter on I(p) gives a success probability bounded by that length divided by 2ρp. The small-pump hypothesis handles p near zero, so even the best attainable success probability tends to zero. Density alone would not establish this probabilistic conclusion.

## What must be checked for vacuum evolution?

Use constraint-compatible initial data, a common regular slicing through the chosen deadline and the same physical observable across signs. On a regular finite domain one would control the elliptic initial-data map and the hyperbolic variations in function spaces with enough spare derivatives for the detector. Sections 13 and 28 of the [paper](../paper/GravityComputer.pdf) explain this route for smooth weak data. [Tice, Theorem 2.4.2](https://www.math.cmu.edu/~iantice/notes/quasilinear_hyperbolic_systems.pdf) supplies local symmetric hyperbolic theory. [Lindblom et al.](https://arxiv.org/abs/gr-qc/0512093) describe the harmonic reduction and constraint propagation. Local existence alone does not prove the uniform response estimate for a strong-field family.

For the rejection alternative, a fixed closed surface with both future expansions strictly negative by a uniform margin remains trapped under sufficiently small changes in the metric and its first derivatives near it. One must establish continuous dependence up to that surface, its persistence in the comparison chart, and that the operating specification excludes it. A [sampled marginal surface](Horizon.md), a missed search and a failed numerical evolution each leave such a claim open.

The [critical amplification protocol](Critical.md) therefore still needs evidence about the actual family. Shrinking tolerances, a growing interaction time, a singular receiver, an increasingly concentrated launch, or a whole uncertainty interval lacking any qualified point each requires a separate analysis.
