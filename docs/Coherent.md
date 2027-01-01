# A NAND that corrects phase and amplitude

Can the same operation restore a negative pulse and a positive one when their phases are slightly wrong? [OpenAI's Vacuum V](Sources.md) motivates adding several paths so the first derivatives of the sum vanish. Here is a signed design target for that experiment. Its gains and input copies are specified by hand. It has no energy ledger, inverse, isolated radiation channel or gravitational evolution. Use the [reversible SDK](PumpedSDK.md) for energy and history checks.

## Try the complex gate

~~~python
from gravity_computer.coherent import Paths, fork, worst_error

left = Paths(restore=(1 + .004j, 1, 1))
a, b = fork(-1 + .03j, -1 - .08j, left, Paths())
assert abs(a-1) < .1 and abs(b-1) < .1
print(worst_error(.1, .0075))
~~~

The sign for bit 0 is +1. Bit 1 uses −1. Errors are distances in the complex plane in units of the clean launch. Each port uses four paths to form the drive f and three to return S(f).

    f(x,y) = (xy − x − y − 1)/2
    S(z)   = z + conjugate(z)/2 − z² conjugate(z)/2

Each term is a cubic a b conjugate(c) with reference arms set to 1. For example the conjugate term uses (1,1,z). The three return paths must see the same f. The tuples in Paths multiply the terms in the order shown, including the constant and the negative cubic. A multiplier 1 means the full nominal gain has already been achieved. Port copies and fresh auxiliary inputs are assumptions.

Locally, with signature (−,+,+,+), the unit-frequency covectors (1,1,0,0), (1,−1,0,0) and (1,0,1,0) are null. The first two minus the third give the distinct null output (1,0,−1,0). Rotating this quartet gives candidate directions. This only checks phase matching. The experiment must also supply nonzero polarized coupling, synchronized overlap at the same frequency, the right coefficients, routing and gain. With physical incoming amplitudes of size ε including the references, a cubic of size ε³ needs net coefficient of order ε⁻² to return to ε. Even correct coefficients on individual rays do not prove the required superposition or suppress other resonances.

## Sharp tolerance for independently perturbed paths

For s = ±1, expansion at s gives

    S(s+u) − s = −s (u²/2 + |u|²) − u |u|²/2.

Thus both real derivatives vanish, even for a phase error. Suppose the inputs are within r of their signs and every complex multiplier is within η of 1. By the triangle inequality the drive error is bounded by d and the output error by E.

    d = 2r + r²/2 + η(2+r)²/2
    E = (3+d)d²/2 + η [3(1+d) + (1+d)³]/2

The first two terms in d bound the unperturbed product expansion and its linear terms. The final term bounds the four path errors. Apply the expansion of S and add the three return errors at magnitude at most 1+d.

Equality is possible. Choose x = y = −1−r. Multiply the four drive terms by 1+η, 1+η, 1+η, 1−η to obtain f = 1+d. Multiply the return terms by 1−η, 1−η, 1+η. The output is 1−E. This witness also works for both ports simultaneously. For r = 0.1 the polynomial increases strictly with η ≥ 0.

| Maximum coefficient error | Sharp output error | Keeps the 10% input guarantee |
|---:|---:|---|
| 0 | 6.73451% | Yes |
| 0.75% | 9.96322% | Yes |
| 0.76% | 10.00757% | No |
| 1% | 11.08233% | No |

The transition is near 0.75829%. A bound below 10% composes by induction for any finite tree with fresh partners. A failure means that some admissible errors leave the disk. It need not flip the sign. Fractional path error is distinct from pump-amplitude uncertainty. Pure delay contributes |exp(iωΔt)−1|, approximately ω|Δt| for small errors. At η = 0.0075 the near-zero delay budget is about 0.00119 carrier periods if all other errors vanish.

Run `python3 -m examples.coherent` for exact rational witnesses and four seeded depth-12 trees. See [results](../results/coherent.txt), [source](../gravity_computer/coherent.py) and [cleared polynomial checks](../formal/Coherence.lean). The example passes complex amplitudes directly to both downstream gates and scores them against an independent truth table.
