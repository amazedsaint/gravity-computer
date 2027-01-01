# A NAND test for the spectral occupation code

**One scalar polynomial specifies two output tracks in an occupation code.** The rule returns the NAND bit exactly on the four clean inputs and cancels all first-order data and reference errors. It requires a separately occupied reference track. This is a deduction for the scalar part of a spectral update. A wave that drives two downstream gravitational interactions remains an open physical requirement.

[SDK](../gravity_computer/occupation.py) · [Tests](../tests/test_occupation.py) · [Finite Lean checks](../formal/Occupation.lean) · [Signed optical model](ExactSwitch.md) · [Gravitational receivers](PairVerdict.md)

## The extra track matters

OpenAI's [*Vacuum gravitational collapse I*, Vi1.1–Vi1.2][vi] represents a fixed zero-preserving Boolean rule by homogeneous polynomials of degree a power of four. It first takes fourth powers of field magnitudes. Its [logic interaction][co] multiplies two spectra and the conjugates of two others. The construction also uses [amplifying paths][gain] and [branches][branch].

Here a bit is **0 for empty, 1 for occupied**. Applying the fourth-power operation directly to signed ±1 data would erase the bit. Other SDK modules retain their own encodings.

An ordinary two-input NAND sends 00 to 1, conflicting with zero preservation. Add a third bit c and prescribe both output tracks by the rule c(1−ab). This preserves 000 and reduces to NAND when c = 1. For complex input samples x, y and reference r take

    u = |x|⁴,    v = |y|⁴,    w = |r|⁴
    H(u,v,w) = w⁴ − uvw²
    φ(z) = (4|z|⁴ − |z|¹⁶)/3
    F(x,y,r) = φ(H(u,v,w)).

The two prescribed outputs are (F,F). The two monomials in H both have degree four. For bits a,b,c their difference is c(1−ab), and φ fixes 0 and 1. When r vanishes the result is zero even for arbitrary data.

| Data | Both tracks at r = 1 | Both tracks at r = 0 |
|---|---:|---:|
| 00 | 1 | 0 |
| 01 | 1 | 0 |
| 10 | 1 | 0 |
| 11 | 0 | 0 |

With p = |z|⁴ we have 3(1−φ(z)) = (p−1)²(p²+2p+3). At zero, 3φ(z) = p(4−p³). These factors give zero real differential at both nominal levels. The chain rule therefore kills both quadratures of every incident scalar variation at each bit triple.

For a common complex profile z multiplying the three bits, homogeneity gives an exact identity

    F(az,bz,cz) = c(1−ab) Ξ(z),      Ξ(z) = φ(|z|¹⁶).

All active tracks have the same shape factor in this calculation. In general Ξ(z) differs from z. Feeding a pulse into another gate requires checking how that profile is regenerated.

## A sharp error bound at one sample

Allow independent complex errors |x−a|, |y−b| ≤ δ and |r−1| ≤ ρ. Put S = |r|⁸ and P = |x|⁴|y|⁴. Then H = S(S−P), with

    L = (1−ρ)⁸ ≤ S ≤ (1+ρ)⁸ = U.

For 0 ≤ δ ≤ 0.05 and 0 ≤ ρ ≤ 0.002, the maximum P is at most 1.05⁸ < 2(0.998)⁸. The inner expression increases with S because its derivative is 2S−P > 0. It decreases with P. For an occupied answer at least one input is zero, so P lies between zero and δ⁴(1+δ)⁴. For an empty answer P runs from (1−δ)⁸ to (1+δ)⁸. Hence the sharp endpoints over each class are

| Target | Least H | Greatest H |
|---|---|---|
| 1 | L(L−δ⁴(1+δ)⁴) | U² |
| 0 | L(L−(1+δ)⁸) | U(U−(1−δ)⁸) |

Every endpoint is realized by real radial perturbations, which are included in the complex disks. The first interval is positive and contains 1. The second contains 0 and lies in [−1,1], as can be checked at the largest allowed radii. On nonnegative t the derivative φ′(t) = (16/3)t³(1−t¹²) changes sign at 1. Since φ is even, both worst errors occur at endpoints.

For δ = 0.04 and ρ = 0.001 the exact rational calculation gives

| Target | Worst error, rounded | Attaining input (x,y,r) |
|---|---:|---|
| 1 | 0.009118092000 | (0, 0, 1.001) |
| 0 | 0.025958711738 | (1.04, 1.04, 0.999) |

Thus **each track error is below 0.026**. An additional complex disturbance of magnitude at most 0.014 per outgoing track keeps each child inside the 0.04 input disk. Induction gives closure for any finite acyclic network of these scalar rules with fresh reference tracks satisfying the tighter bound. As a failure control, x = y = 1.05 and r = 1 gives error 0.069287500737…, exceeding even 0.064.

## Test the two branches

~~~python
from fractions import Fraction
from itertools import product
from gravity_computer.occupation import tracks, error_certificate

for a, b, c, d in product((0, 1), repeat=4):
    u, v = tracks(a, b, 1)
    left = tracks(u, c, 1)
    right = tracks(v, d, 1)
    assert left == (1-(1-a*b)*c,)*2
    assert right == (1-(1-a*b)*d,)*2

assert error_certificate().worst < Fraction(26, 1000)
~~~

Run `python3 -m unittest discover -s tests -p test_occupation.py` and `lean formal/Occupation.lean`. Integer and Fraction inputs give exact SDK results. Lean checks polynomial identities, clean routing and endpoint comparisons with denominators cleared. The complex disk reduction and the monotonicity argument are given above.

## Scope of this calculation

The [spectral relay](Relay.md) gives a separate whole-line estimate for both polarizations. Its [finite experiment](RelayTest.md) tests masked branches with the same operands and a new reference at each step.

[Paper I][vi] distinguishes an ideal spectral operation, a leading operation using dilations and cutoffs, and an exact model with further corrections. Even its ideal spectral update includes neighboring frequencies, a mask and convolution. Our calculation isolates the **pointwise scalar polynomial** inside that update. It assumes aligned inputs. The two SDK values are prescriptions for output tracks. A gravitational construction still needs the two sets of terminal embeddings, a sustained reference, timing and gain along both paths, full error estimates including edges and leakage, and evidence of physical energy and history transport. The [measured port limit](PairVerdict.md) concerns a different launch and full tensors at one time.

[vi]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17886-L17917
[co]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15950-L15962
[gain]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12555-L12563
[branch]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12627-L12633
