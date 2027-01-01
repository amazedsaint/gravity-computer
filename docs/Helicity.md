# When a gravitational polarization carries a scalar signal

**At the specified resonant crossing a single elliptic polarization is closed under the local quartic interaction.** With the same line identified on the receiving screen, scalar gains, path sums and exact cancellation preserve it. A slight polarization disagreement can leave an entirely opposite-helicity signal after cancellation. Its absolute size matters even when a ratio ceases to be useful.

[Interactive polarization experiment](../examples/polarization.html) · [Local Einstein calculation](Resonance.md) · [Coefficient table](../results/resonance.txt) · [Lean proof](../formal/Helicity.lean) · [Four-arm gate](Arms.md)

## One line on the four screens

Fix the crossing parameter t = 1/2 and the polarization frames in [the resonance calculation](Resonance.md). Write a positive-frequency pair as ℓ_q(a) = (a,qa) in the basis (h+,h−). The input to the four-linear signed operation consists of two positive-frequency pairs and the conjugates of the other two. For real q, conjugating a pair just conjugates its scalar amplitude in these signed frames.

The coefficient table gives two multilinear polynomials for the outgoing transverse trace-free residual, with a common normalization 1024/75 removed. For each subset of the four slots, use the secondary component in those slots and the primary component elsewhere. The indicated coefficient multiplies that product. On substituting the common line, a subset of size j contributes qʲ times the same scalar product

    u = a₁ a₂ conjugate(a₃ a₄).

Summing the table by subset size gives the outgoing pair (1024/75) u (P(q),Q(q)), where

    16384 P(q) = 16384 + 648q − 527q² + 648q³ + 64q⁴,
    16384 Q(q) = 64 + 648q − 527q² + 648q³ + 16384q⁴.

Here P and Q denote helicity polynomials. The Lean definition `vertex` multiplies the normalized table by 65536 to make it integral. Its `P` and `Q` are the polynomials multiplied by 16384. The mixed imaginary terms have opposite signs in the two rows. They vanish on substitution of the common line.

## Closed form and bounds

The required equality Q(q) = qP(q) has the factorization

    16384 (Q(q)−qP(q)) = (1−q) F(q),
    F(q) = 64 − 15672q − 16847q² − 15672q³ + 64q⁴.

For 0 < q < 1 put z = q + 1/q. Then F(q) = q² (64z²−15672z−16975). The quadratic has one root above 2 and one negative root. On this interval q + 1/q decreases strictly from infinity to 2. Consequently the unique solution in the interval is

    z = (15672 + √249957184)/128,       q★ = 2/(z + √(z²−4)).

Substituting integer numerators with common denominator 10¹⁵ gives opposite signs of F at the endpoints below. To bound the coefficient use the lower endpoint in all positive terms of P and the upper endpoint in its negative term, then reverse these choices.

    0.004065878172545 < q★ < 0.004065878172546,
    13.655521683832 < (1024/75) P(q★) < 13.655521683833.

The inequalities give a nonzero scale independent of u. Normalizing the residual by this scale produces exactly ℓ_q★(u), even if an amplitude vanishes. For the particular secular solution the scale also includes the factor 1/(2i r) with r = 3/4. Neither coefficient is a measured finite-pulse gain.

## Closure under routing and a failure at zero

For any complex scalar b, multiplication by b sends ℓ_q(a) to ℓ_q(ba). Adding two pairs sends ℓ_q(a), ℓ_q(d) to ℓ_q(a+d). Iterating these two identities works for all finite path sums with a shared q. Exact cancellation gives (0,0). These identities assume that transport preserves the line in the chosen screen convention. Rotations of the screens generally change the relative helicity phase.

A ratio bound on each ray separately cannot guarantee this closure. For any nonzero a and nonzero error e,

    ℓ_q(a) − ℓ_(q+e)(a) = (0,−ea).

The residual lies entirely in the secondary component for arbitrarily small e. Four such secondary inputs yield an outgoing secondary-to-primary ratio of 256 when their product is nonzero, by the last row of the table. A contraction theorem for ratios near the primary polarization cannot be applied across this subtraction.

A separate absolute calculation is possible. Suppose the same scalar calibration acts on both helicities, the two restoration stages preserve their screen conventions and the residual (0,η) reaches all four terminals unchanged. Set p = |η|⁴, A = P(q★), c = 1/256. The first and second normalized interactions give

    T = p (c,1)/A,         S = p⁴ (Q(c),P(c))/A⁵.

The second equality follows by reversing the two coefficients, since P and Q have reversed coefficient lists and T is real. Thus for |η| ≤ 1 each component of (4T−S)/3 has magnitude at most (4 + 1.001) |η|⁴/3, using A > 1 and |P(c)|, |Q(c)| < 1.001 by substitution. This shows how the absolute residual can shrink even when the polarization ratio is large. Unequal transport or fresh errors between these two interactions require separate bounds.

## What is checked

Run `lean formal/Helicity.lean`. The proof checks substitution into the paired table, factorization, the reciprocal and discriminant identities, the integer endpoint comparisons, conditional normalization, path sums, the mismatch identity and the pure secondary interaction. The real root argument and the final absolute estimate are given above. The coefficient table comes from [a separate exact computation](../experiments/resonance/quartic.py). The formal algebra does not construct a background metric, a propagation path or a controller for the polarization.
