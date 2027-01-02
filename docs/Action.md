# Turning a gravitational wave and making two copies

A change of axis can break a particular momentum constraint. It can still leave a different quantity unchanged. Follow the **difference between two possible input waves**. A strong but identical reference wave drops out of this difference. In a sequence of linear converters that preserve positive wave action, the difference has one fixed budget to spend at both receivers.

**Conditional obstruction.** Two independent, equally served output modes each get at most 1/√2 of the incident difference in action-normalized amplitude. Reorienting the stages cannot improve that bound under the assumptions below. This tests transport and fan-out. It leaves open active gravitational scattering, a different encoding or an independently powered receiver.

[SDK](../gravity_computer/action.py) · [Canonical examples](../experiments/action.py) · [Exact and numerical checks](../results/action.txt) · [Lean algebra](../formal/Action.lean) · [Ray geometry](Reversal.md)

## When the argument applies

1. Work on complete free incoming and outgoing radiative modes with a conserved symplectic form. Remove gauge directions. Identify positive-frequency data with complex amplitudes z, normalized so that the symplectic form is Im⟨z,w⟩. For a narrow packet, squared norm measures action, proportional to energy divided by angular frequency. Include both helicities and every outgoing channel.
2. Each fixed-background linear evolution intertwines translation along its own future null direction on the incoming and outgoing data. This requires a symmetry of the scattering problem, including the boundary conditions. Exclude a zero-momentum sector and sources of extra flux. Match complete data in flat regions by future-preserving inertial changes of frame or free propagation.
3. The backgrounds and all ancillary inputs are identical for both symbols. Work with the difference normalized to unit norm. Require the same action separation between the intended child symbols as between the parent symbols. A prescribed change in phase, carrier or logical sign can be included in each target template.

In units c = 1, on a flat null mode the translation label for axis n is κ = ω−k·n. For ω = |k| it is nonnegative. For the complex conjugate it is nonpositive. Only exact co-propagation can give zero, a set of zero measure for ordinary square-integrable angular spectra. Singular plane modes require separate treatment. Translation invariance preserves the spectral sectors. Thus each stage preserves positive frequency, even when the next stage uses a different n. Time-oriented inertial changes also preserve the future light cone.

Let J be multiplication by i on positive-frequency amplitudes and Ω the symplectic form. A stage S commutes with J, so

    ‖Sz‖² = Ω(Sz, JSz) = Ω(Sz, SJz) = Ω(z,Jz) = ‖z‖².

Composition preserves this identity. Projecting away ordinary positive-action output channels can only reduce the available norm. The proof needs no global common axis. It does need the individual intertwining and complete matching. Simply cutting and joining differently oriented metrics need not satisfy either Einstein's equations or these boundary hypotheses. In particular the [causal counterexample](Reversal.md#a-direct-causal-counterexample) supplies no such complete map.

The [4/3 and 5/6 shifts](Conversion.md) change energy per action. A beam narrowed in cross section can have large field gain at its center with unchanged integrated action. A frequency increase from 600 to 800 Hz raises energy by one third at constant action. Two equally supplied 800 Hz outputs then have at most two thirds of the original energy apiece. Each would need four thirds to reproduce the full incident action.

## How much gain is missing?

Let d be the output difference and rⱼ the m unit receiver templates. Require each complex reading ⟨rⱼ,d⟩ to be within ε of its target of unit magnitude. If the absolute pairwise overlaps are at most μ, the Gram matrix has largest eigenvalue at most 1+(m−1)μ by the absolute row sums. Therefore

    m(1−ε)² ≤ Σ |⟨rⱼ,d⟩|² ≤ [1+(m−1)μ] ‖d‖².
    q = (1−ε) √[m/(1+(m−1)μ)] ≤ ‖d‖.

Two orthogonal outputs with ε = 0.04 need squared gain 1152/625. The excess above one is 527/625. A passive experiment can fake both readings if the templates overlap by at least 0.8432. For two templates rephase them to real overlap μ and take the normalized sum. Both readings are √[(1+μ)/2]. Those readings share one field. They cannot spend its action twice under independent loads.

This tolerance is on the symbol difference. A bound on each symbol must first be converted to a bound on the difference by the triangle inequality. Likewise a bound on a point measurement says nothing about a normalized packet without specifying area, duration and mode shape.

## What a time-dependent pump must accomplish

Allow a more general real-linear symplectic map Tz = Az + B conjugate(z). B is the coefficient that mixes frequency signs. Let u be the unit input difference and b = ‖B conjugate(u)‖. Evaluate Ω(Tu,T(iu)) = 1. The cross terms drop out and ‖Au‖²−b² = 1. For q > 1,

    q ≤ ‖Tu‖ ≤ √(1+b²)+b,      so b ≥ (q²−1)/(2q).

For a phase-preserving copy also require i u to produce i times the same complex target in the same filters within ε. Averaging the two phase-corrected outputs gives Au = [Tu−iT(iu)]/2 with the same error limit. Thus b ≥ √(q²−1). A magnitude-only test cannot infer this stronger bound.

| Two disjoint outputs | Required gain | Minimum b for one quadrature | Minimum b preserving phase |
|---|---:|---:|---:|
| Exact copies | 1.414214 | 0.353553 | 1 |
| 4% difference error | 1.357645 | 0.310538 | 0.918259 |

Both bounds are sharp for **abstract canonical maps**. For one quadrature take coefficients (q+1/q)/2 and (q−1/q)/2 on the signal mode. The orthogonal quadrature shrinks by 1/q. For both quadratures add one unused mode, take A = q times identity on that pair, and B = √(q²−1) times the matrix exchanging the pair. In either case an orthogonal matrix sends the first axis to the equal superposition of the desired ports. The code checks the full real symplectic matrix, including the unused modes. These are algebraic saturation examples. No pump, splitter or gravitational implementation is supplied by the matrices.

**Next falsification test.** Propagate u and i u through a localized, time-dependent interaction without null translation symmetry. Recover the two combinations giving Au and B conjugate(u) on complete boundary data. Monitor residual flux, finite aperture, both helicities, the extra outgoing modes and pump depletion. A positive result needs the projections at both receivers in addition to the norm. A nonlinear gate with data-dependent backreaction requires a new finite-difference analysis. The bound on the linearized map alone does not decide it.
