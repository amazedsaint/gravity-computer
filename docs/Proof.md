# What is proved about the optical switch?

For the [three-section design](ExactSwitch.md), one fixed choice of lengths and harmonic supplies works for all four input words. Both output **fields** equal the signed NAND value. For nearby complex signals with these supplies held fixed, each output error is bounded by a constant times the square of the data error. The statements concern classical, lossless, phase-matched modes.

[Lean source over the reals](../formal/analysis/Optical.lean) · [Dependency report](../results/optical_proof.txt) · [Finite tolerances](IndependentBounds.md) · [Phase control](PhaseControl.md) · [Adder check](AdderCheck.md)

## A direct proof using the field equations

Write the complex equations as s′ = conjugate(s)b and b′ = −s². The vector field is polynomial in four real variables. Differentiating |s|²+|b|² gives zero. The usual local existence and uniqueness theorem for smooth ordinary differential equations, together with boundedness on every finite interval, gives a unique global solution. The same equation can be followed in reverse with both final modes. The Lean development checks conservation, explicit nominal trajectories, their first variations and inequalities for arbitrary supplied perturbed trajectories. It does not invoke a general existence theorem for all complex inputs.

For real initial fields the explicit paths

    s(z) = kE / cosh(h−Ez),      b(z) = E tanh(h−Ez),      k = ±1

solve both equations by differentiation. The [equalizer and final supply](ExactSwitch.md) use cosh(3w) = 4 cosh³(w) − 3 cosh(w) and cosh(arcosh 3) = 3. The intermediate magnitude is A = √2/3. Choose a positive root w of

    (1−sinh² w) cosh w − 2w sinh w = 0.

Continuity and the values at 0 and asinh(1) suffice for existence. Substitution λ = sinh w gives the strictly decreasing calibration equation in the design. Set B = A sinh w, t = 2w/(A cosh w). The middle path has E = A cosh w and h = w. It starts at (a,B) and ends at (a,−B), with a = kA. In particular a²−B²−ta²B = 0. The theorem `exactNAND` quantifies the root before the two input bits. Thus the calibration is shared.

## A second derivation of cancellation

Around any of these real solutions let x+iy and p+iq be signal and harmonic variations. Linearizing gives

    x′ = bx + sp       y′ = −by + sq
    p′ = −2sx          q′ = −2sy.

There are four conserved quantities, obtained by differentiating each line and substituting the equations.

    H = sx + bp              J = 2sby − s²q
    C = p − bx/s + zH        R = 2sy + bq + zJ.

The nominal signal never vanishes. For instance (p−bx/s)′ = −H and (2sy+bq)′ = −J. This derivation needs neither a phase integral nor differentiation of a root-dependent length. For arbitrary x(0), y(0) and fixed pumps p(0)=q(0)=0, the four equalities at the endpoints imply

    (a²+B²)x(t) = (a²−B²−ta²B)x(0)
    (a²+B²)y(t) = (a²−B²−ta²B)y(0).

Both coefficients on the right vanish. Meanwhile Bp(t)=−a x(0) and a q(t)=−2B y(0). The harmonic determinant is 2. The proof constructs solutions of the variational equations for every incident direction and proves cancellation for all such solutions. The third section receives zero signal variation and its own unperturbed harmonic. Its outgoing signal variation is zero, including after division by √2 at the splitter.

## A nonlinear check that does not assume differentiability of the flow

Write D=(x,y,p,q) for the full displacement from a real trajectory, V for its first variation with the same initial data, and F for the quadratic vector field. Use

    W(D) = 2(x²+y²) + p²+q²,    U = W(D),    R = W(D−V).

Here R denotes a squared remainder. Suppose both initial powers are at most 16. This loose ceiling holds in a neighborhood of all the clean trajectories. Each harmonic component is then bounded by 4 throughout propagation. The exact difference equation uses the linearization at the midpoint. If d+ie represents the sum of the two harmonic fields, direct expansion gives U′ = 2[(x²−y²)d + 2xye]. In particular U′ ≤ 16U.

The remainder solves the nominal variational equation forced by F(D). The weighted inner-product inequality 2⟨D−V,F(D)⟩ ≤ R+W(F(D)) and W(F(D)) ≤ U² yield R′ ≤ 17R+U². Therefore

    (R+U²)′ ≤ 33(R+U²).

Differentiate the product with exp(−33z). It is nonincreasing and R(0)=0. At the middle exit the signal components of V vanish, so twice the squared complex signal error is bounded by exp(33t) U(0)². Applying the ordinary inequality to the first and third sections gives the result below. Let x be twice the squared error in the combined input mode and w twice the squared error just before splitting.

    w ≤ exp(16t₃) exp(33t₂) [exp(16t₁) x]².

The exact combiner is linear and each splitter child receives the incident error divided by √2. Hence the complete child error is quadratic in the data displacement. A bound of this form implies a zero real Fréchet derivative. The large coefficient is useful for establishing order only. The [independent interval calculation](IndependentBounds.md) supplies meaningful finite margins and covers uncertain pumps and lengths.

## Reproduce the real analysis proof

Install Lean and Lake matching [lean-toolchain](../lean-toolchain). From the repository root, use the following commands.

~~~bash
python3 tools/check_optical.py --fetch
python3 tools/check_optical.py
~~~

The first command needs Git, network access and several GB of space for the pinned Mathlib packages and compiled imports. The second uses the local installation. For each named theorem the checker inspects the dependency report. The analysis lives in a separate Lake package to keep the [standard-library checks](Reproduction.md) available without Mathlib.

| Result | Lean declarations |
|---|---|
| Positive calibration and shared four-word solution | `positiveRoot`, `path`, `equalizer`, `middle`, `output`, `exactNAND` |
| First integrals, existence and transfer of variations | `integrals`, `directions`, `variationExists`, `cancellation`, `stationaryOutput` |
| Nonlinear transfer of actual solution differences | `conserved`, `estimates`, `comparison`, `quadraticTransfer`, `ordinaryTransfer`, `quadraticCascade` |
| Joint phase rotation of a nominal path | `rotate` |

The endpoint inequalities hold for any solutions satisfying the stated data, lengths and power bounds. The source distinguishes those inequalities from existence of the nominal solutions. The interval programs, dispersive simulations, vacuum evolution and experimental realization require their own checks.
