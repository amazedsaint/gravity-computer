# Two NAND readings in a Newtonian three-body return

**Conditional result.** Assume the symplectic approximation theorem in OpenAI’s three-body manuscript. For any three positive masses in the plane at fixed negative energy, there exists a common iterate of a regularized return map with two signed NAND readings in section coordinates. Each reading is within **3/100** of its target throughout four input balls of radius 1/10. A conjugate coordinate identifies the original input word. The same construction proves a limit on reuse. For three words the output leaves every allowed input ball.

[Lean implication](../formal/Newtonian.lean) · [Exact target SDK](../gravity_computer/newtonian.py) · [Tests](../tests/test_newtonian.py) · [Research sources](Sources.md)

## The assumed result

OpenAI, [*Symplectic approximation and scattering in the Newtonian three-body problem*, Theorem 1.1 and conventions, lines 98–126](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Symplectic-approximation-and-scattering-in-the-Newtonian-three-body-problem-December-29-2026/build/main.tex#L98-L126), 29 December 2026, states the following.

Fix three positive masses in dimension d = 2 or 3 and a negative energy. Prescribe smooth symplectic embeddings on neighborhoods of finitely many disjoint closed balls in the 2d-dimensional canonical space. Their images of these balls must also be disjoint. Given any finite order k ≥ 0 and ε > 0, the manuscript claims the existence of a transverse section, a forward return branch R, a positive integer n, an analytic chart Ψ and arbitrarily small nonzero angular momentum such that Ψ⁻¹RⁿΨ approximates all the embeddings in Cᵏ to error strictly less than ε on the respective balls. The chart pulls the section form back to a positive constant times the standard form. Its domain can contain a prescribed enclosing ball.

This is a reduced flow with center of mass removed and rotations preserving the chosen angular momentum quotiented out. Isolated binary collisions are regularized. A traversal can cross the section on the way to its endpoint. Intermediate iterates can leave the chosen patch. A common n counts traversals and need not give equal physical time for different inputs. The branch, section, chart, n and angular momentum can depend on the prescription and requested tolerance.

We use d = 2, k = 0, with uniform error less than 1/200 in every coordinate. A Euclidean bound ε = 1/200 suffices. For a different normalization of the C⁰ norm take a smaller tolerance if required. The [formalization record](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/391.md#L25-L36) links a [comparison statement](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/ComparatorChallenges/ThreeBodySymplecticApproximation.lean#L548-L570). It orders the masses, which can be achieved by relabeling them. The proof below treats the dynamical theorem as an explicit premise. We have not independently verified its proof.

## Four disjoint affine prescriptions

Use dimensionless coordinates (q,p) in the chosen chart, with q = (q₁,q₂), p = (p₁,p₂) and symplectic form dq₁ ∧ dp₁ + dq₂ ∧ dp₂. No coordinate here is assumed to be a raw physical position or velocity. For input bits a,b let

    i = 2a+b             cᵢ = (1−2a, 1−2b)
    Yᵢ = 1−2 NAND(a,b) = 2ab−1.

The input set Bᵢ is the closed Euclidean ball ‖q−cᵢ‖² + ‖p‖² ≤ 1/100. Each distinct pair of centers has at least one coordinate separated by 2. Thus the balls are disjoint. Specify the target map gᵢ(q,p) = (Q,P) by

    Q = (Yᵢ,Yᵢ) + (q−cᵢ)/4
    P = (i,0) + 4p.

| Bits | Center q | Target Q at center | Target P at center |
|---|---|---|---|
| 00 | (+1,+1) | (−1,−1) | (0,0) |
| 01 | (+1,−1) | (−1,−1) | (1,0) |
| 10 | (−1,+1) | (−1,−1) | (2,0) |
| 11 | (−1,−1) | (+1,+1) | (3,0) |

Each gᵢ is a global smooth embedding. Its inverse on that branch is q = cᵢ + 4(Q−(Yᵢ,Yᵢ)), p = (P−(i,0))/4. Since dQⱼ = dqⱼ/4 and dPⱼ = 4dpⱼ, each two-form dQⱼ ∧ dPⱼ equals dqⱼ ∧ dpⱼ. The two readings can contract only because other directions expand in this construction.

On Bᵢ the first conjugate output P₁ belongs to [i−2/5, i+2/5]. These intervals leave a gap of at least 1/5 between distinct indices. Hence the four image sets are disjoint even when three words require the same two answers. All four balls and their images fit inside the closed ball of radius 4 about zero. Indeed the image centers have norm at most √11 and the image displacements have norm at most 2/5.

## Strict margins and failure of direct reuse

The hypotheses on the affine targets allow the stated theorem to supply a single chart return F = Ψ⁻¹RⁿΨ common to all four words. Denote its coordinates by Q̂ and P̂. For j = 1,2 the triangle inequality gives

    |Q̂ⱼ − Yᵢ| < 1/200 + (1/10)/4 = 3/100
    |P̂₁ − i| < 1/200 + 4/10      = 81/200
    |P̂₂|     < 1/200 + 4/10      = 81/200.

Both Q̂ signs therefore give NAND in the signed convention. Nearest-integer decoding of P̂₁ recovers i since 81/200 < 1/2. Different history intervals have a separation of at least 19/100. For i ≥ 1 one has P̂₁ > 119/200, whereas every admissible input has |p₁| ≤ 1/10. For those three words, directly feeding back the whole state violates the input promise. The argument gives no guarantee of direct reuse for i = 0 either.

The [Lean file](../formal/Newtonian.lean) checks the affine algebra and these inequalities with denominators cleared. The theorem `conditionalReadout` takes an approximation principle for the four balls, a common diagonal linear part and arbitrary translations. The predicate `realized` encodes membership in the desired family of return maps on the input set. A map can be extended arbitrarily elsewhere for this purpose. The existence of the physical map and smooth chart enters solely through that premise. The local proof has no access to a three-body solver.

## Check the prescription in Python

~~~python
from fractions import Fraction as Q
from gravity_computer.newtonian import affine_target, decode, recover_target

point = (1, -1, Q(1,10), 0)           # boundary of the 01 ball
target = affine_target(point)
assert target == (-1, -1, Q(7,5), 0)
assert recover_target(target) == point
label = decode(target)
assert label.children == (1, 1)
assert label.inputs == (0, 1)
~~~

The SDK uses integers and exact fractions. It rejects off-domain inputs and checks the strict reading envelopes. These envelopes are necessary bounds. Passing them does not certify the actual trajectory of any specified initial condition. To repeat the validation use

~~~bash
python3 -m unittest discover -s tests -p test_newtonian.py -v
lean formal/Newtonian.lean
~~~

## What the corollary establishes

The approximation theorem supplies an existence claim in adapted section coordinates. It gives us no numerical chart, selected orbit, launch tolerance in physical units or method for producing two independently routed outputs. The reversible bookkeeping resembles the [three-section optical switch](ExactSwitch.md), where residual harmonic modes store variations. The optical model has a separate material interaction and an explicit splitter.

The [Newtonian tidal circuit result](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Tidal-observation-and-steering-in-the-Newtonian-N-body-problem-December-29-2026/build/main.tex#L987-L1030) concerns cell permutations on a success set. The [universal machine law](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Universal-computation-and-algorithmic-randomness-in-Newtonian-gravity-December-29-2026/build/main.tex#L121-L148) concerns unconditional output weights. Neither result is required here. This corollary concerns three point masses and does not derive a nonlinear coupling for vacuum gravitational waves.
