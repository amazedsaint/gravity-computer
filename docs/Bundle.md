# Protect each mirror by shaping the source

Averaging large mirror motions after readout can hide a saturated sensor. Instead divide a fixed emission into twelve rotated copies. Each copy changes the gravitational field before the light returns. The same symmetry suppresses the harmful motion inside a hollow ring while preserving a useful phase outside it.

**Conditional result.** For a specified first-order source, each 1 cm free arm stays below 0.0041 detuning units in four read windows. The budget is 0.005. The same source gives less than 3% wrong-port power in an ideal three-ray optical readout. Both calculations assume prescribed emission. No physical mechanism for supplying the required energy or forming the symmetric beams is established.

[SDK](../gravity_computer/bundle.py) · [Bounds and numerical controls](../results/bundle.txt) · [Independent quadrature](../experiments/radar.py) · [Finite ray derivation](Radar.md) · [Folded phase](Emission.md)

## One source for both tests

Use the conserved two-beam decay and recoiling targets. Set D = 850 m and Z = 10 m. Time labels are ct in metres. At T = −D+s convert resting energy 2E into two opposed null pulses, each of energy E. They reach the targets at −D and 3D at time D+s. Each target starts at rest with energy E, ends with energy 2E and recedes at c/2. Use the same angular weights on all legs of each decay. The total energy is shared among copies. The linearized stress is conserved at every vertex.

Put the sources on an annulus of radii 0.29 to 0.31 m. Each element and its opposite have equal weight and the same radius and time. Allow |s| ≤ 0.0001 m, about 0.334 ps. After integrating over time the probability measure on radius and azimuth must differ from a twelvefold rotationally symmetric one by at most η = 10⁻⁷ in total absolute signed mass. For discrete matching positions this is the sum of absolute weight errors. Moving a fraction f to an unrelated location can cost 2f. This condition is stringent for narrow beams. An exact equal replica every 30° satisfies it for any base profile. Timing can differ between antipodal pairs within the stated window.

Use wavelength 1064 nm, phase scale kA = 0.252127192142 and A = 4GE/c⁴. This needs E = 1.29181 × 10³⁶ J in **each** direction for one unit, or 2.87 × 10¹⁹ kg equivalent for both. A full-width pulse implies mean combined power about 3.87 × 10⁴⁸ W. At 2.1 units the two directions release 5.43 × 10³⁶ J. The target distance is 1.7 km per beam, or 5.67 µs of flight. The gravitational length A is about 42.70 nm per unit. Its ratio to the inner radius, even at 2.1 units, is below 3.2 × 10⁻⁷. This coarse scale does not control local focusing or exclude collapse. Concentrated beams require finite profiles and a nonlinear field calculation.

## Inside the annulus

Take the [radar length](Radar.md) between an initially resting central clock and a freely falling mirror L = 0.01 m away. Return at T = 14 + λ c/(2π × 50 kHz), with λ within 0.06 of 1, 2, 3 or 4. These ray segments avoid the emission and absorption fronts. The near absorption front has passed at windows 2 through 4 and the far front at window 4. The estimates apply to any arm orientation. No angular averaging of receiver outputs is used.

Set t = T+Z−L−s, a = 840 m, g = AL/X₀ < 0.121 m, X₀ = 3.549 nm. Then 0 < t < 3900. For a pair at relative angle α and radius ρ the kick in detuning units divided by g is

    (t/L²) Σₙ≥₁ (L/ρ)²ⁿ cos(2nα).

Rotations through multiples of π/6 annihilate every frequency except multiples of twelve. The ideal geometric sum is bounded by 1/(29¹²−1). On arbitrary antipodal errors the sum is at most 1/(29²−1) = 1/840. Separate the common coefficient T+Z−L from the signed time shift. The worst absolute kick per g is bounded by

    10⁴ [3900/(29¹²−1) + (3900η + 0.0001)/840] < 0.005834 per metre.

**Smooth emission and recoil.** Use the axial midpoint response per g,

    t(t+2a)/(4a³) + Σ (x−1)²(x+1)/[8b(x+2)],
    b in {860,2540},    x = (t−860)/b.

Include a summand only for x ≥ 1. Each term increases with t in its active interval. Evaluation at 3900 bounds the sum by 0.009946 per metre. The remaining finite geometry error is below 10⁻⁶ per metre, as follows.

1. The largest tip-to-ray transverse separation is h = 0.32 m. In the [emission formula](Radar.md#emission), |p|/L ≤ 32 and |f′| ≤ [1/4+3(a+t)²/(8a²)]/a³ < 13/a³. Inversion gives mean p equal to L at each emission time. The ray and clock terms add at most h²/a³ to the error, giving (32 × 13 + 1)h²/a³.
2. For a [recoil leg](Recoil.md) let W = t−860, q = 1−β² and v be the squared transverse separation. In the active window, 1 ≤ W/b < 4. In C, differentiate (W−r)/(r Q(r)) with r = √(b²+v) and Q(u) = √[(b+βu)²+qv]. The result has magnitude at most (1/2+1.5 W/b)/b³ since r,Q ≥ b and dQ(r)/dv ≤ 1/b. Differentiating the integral adds at most [0.5 W/b+0.75(W/b)²]/b³ including its moving lower endpoint. Including the prefactor gives |∂C/∂v| ≤ 11|k_leg|/b³. The mirror error per signed energy magnitude is at most 32 × 11 h²/b³.
3. On either ray each inverse Q differs from its axial midpoint value by at most h²/(2b³)+L/b². Include both the line integral and the clock subtraction with their factors of one quarter. Their combined error per signed energy magnitude is at most (h²/b³+2L/b²)/2. The sum of absolute energy multipliers at both targets is eight. Taking b ≥ 860 bounds all finite corrections together by 6.35 × 10⁻⁷ per metre.

For total source count at most 2.1 the resulting absolute detuning is below 2.1 × 0.121 × (0.009946+0.000001+0.005834) < 0.0041. The [rational calculation](../experiments/bundle.py) checks the comparisons. Lean checks finite identities. The Green function and differentiation arguments are analytic.

## Outside the annulus

Use three falling mirrors at radii b = 1, 1.574914915 and 4 m, at azimuths 120° apart. A coherent probe initially travels along +z and folds inward to the clock at T = 14. For one source element let p = b−ρ cos α, d² = p²+ρ² sin² α, R = √(a²+d²), w = 864−b−s. Let J be the integral of inverse source distance along the inward ray. Up to a common term the [folded delay](Emission.md) per A is

    F = −log(d/1 m) − J − (24−b−s)p/d² + p/(R+a) + (p−a)(w²−R²)/(4R³).

At ρ = s = 0, the span between outer and inner paths lies between 16.61379785 and 16.61379787. The middle and outer phases relative to the first are within 10⁻⁸ rad per unit of 2π/3 and 4π/3. This is a reference calculation. The actual profile keeps radiation off the central clock.

Outside the ring, expand log d in ρ/b and differentiate in b to obtain p/d². With r = 0.31 in metre units, the errors from log b and 1/b are bounded in their respective units by S = r¹²/(1−r¹²)+ηr/(1−r). For the log term we drop the extra divisor n. The log and radial terms together cost at most 24S + 0.0001/(1−r). The changes in p and R are at most r. Integrating the inverse-distance change for J costs at most 4r/840². The square difference |w²−R²| is below 42000 and its change is below 523. Thus the remaining smooth error is at most

    r/1680 + 4r/1680² + 4r/840²
    + (42000r+841 × 523)/(4 × 840³) + 3 × 841 × 42000r/(4 × 840⁴).

The total delay error per A is below 0.0007. Each path phase is within 0.0004 rad of the ideal phase up to a common offset, including calibration and all 2.1 units. In the normalized three-point Fourier combiner, a count within 0.1 of an integer adds at most 0.1(2π/3)√(2/3) of field error after centering the phase. Unitarity bounds wrong-port power by the squared total field error, below 0.030. Assign ports zero and one to true, port two to false. This is a powered optical NAND reading under ideal coherent collection.

## Failure cases

| Free-arm lag | Twelve copies | Six copies | Twelve copies with 10⁻⁶ moved to an aligned pair |
|---:|---:|---:|---:|
| 1 | 0.000277 | 0.003667 | 0.003026 |
| 2 | 0.000745 | 0.007442 | 0.006176 |
| 4.06 | 0.002511 | 0.016020 | 0.013465 |

These computations use ρ = 0.30 m, total count 2.1 and aligned axes. The last column exceeds the imbalance allowance by design. Direct retarded acceleration and light-path quadrature agreed with the SDK within 3 × 10⁻¹¹ on the comparison grid. A 624-point sweep sampled orientations, lag windows, pulse endpoints and radii.

The estimate is for central rays, exactly inverted pairs and individual free point mirrors. A supported mirror can respond to the pulse during a front crossing. A real instrument also needs alignment, finite-aperture transfer, detector noise, elastic response and optical backreaction. The estimate cannot be inserted as a bound on a damped cavity. It leaves source generation, restoration, fan-out and gravitational reuse open.
