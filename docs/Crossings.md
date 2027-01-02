# How much can the parent deliver through a second crossing?

Imagine measuring two outgoing waves after a signal meets two pumps. Now move the instruments downstream and let two pairs of fresh pumps interact with the emitted field. How much of the original signal can reach **both** instruments?

In one fixed arrangement of vacuum packets the weaker of the two fifth-order amplitude gains is below **2.357 × 10⁻⁶³** for a combined pump budget of 2.862 × 10¹⁹ J at 900 Hz. The calculation allows arbitrary pulse shapes, phases, arrival times and polarizations inside the stated frequency bands. It keeps the intermediate gravitational field through the second interaction.

[Change the pump budget](../examples/crossings.html) · [Integer bounds](../results/two_crossings.txt) · [SDK](../SDK.md#pay-for-both-crossings)

## Seven incident beams and two readings

Use dimensionless spacetime coordinates in units L=c/(2πf) and L/c. A positive frequency component has phase exp[i(ωt+p·x)] with ω=|p|. A real wave includes its conjugate. The central frequency is one. The central spatial wavevectors are

    S = ( 3,4,0)/5       H = (−3,0,4)/5
    D = ( 3,0,4)/5       R = (−3,4,0)/5.

Each symbol here also denotes the future frequency label with that spatial part. The identity S+H=D+R allows two pumps S,H and a signal D to excite R. Take the screen seed z for S,R and y for H,D. Complete each oriented frame with n×e where n=p/ω and e is the seed. For σ=±1 rotate the D frame to (σ f_R,−σ e_R,n_R), where f_R=n_R×e_R. Call this rotation Uσ. The fresh pumps are incident from the rotated directions. No element of the apparatus turns the emitted beam.

~~~text
                  D and two pumps S,H
                            │
              full field near −R at the join
                       ╱         ╲
           add U₋S and U₋H     add U₊S and U₊H
                   │                   │
                 U₋R                 U₊R
~~~

For either observation the five signed incident leaves are −S,−H,D,UσS,UσH. The first three sum to −R at their centers. This sign accounts for the second conjugation. Restrict each spatial spectrum to a ball of radius r≤0.001 about its carrier. The output test occupies a ball of radius 5r. The [exact support count](../results/cubic_exact.txt) checks 7,183 signed counts through degree five. Only the intended five leaves reach each output. Each is used once. Other orders and other bands still carry fields.

Write a for the two plus and cross amplitudes in the convention with no Fourier prefactor in the incident wave integral. Define N(a)=‖ |ω| a ‖₂. Test the frequency-weighted outgoing amplitude Aσ against an arbitrary unit L² test in its band. We will prove

    N(Aσ) ≤ C(r) N(S) N(H) N(D) N(UσS) N(UσH).

The same inequality holds for the change when only D changes, since the selected coefficient is linear in D. This is an amplitude bound through a specified order of the vacuum expansion. It does not constrain the full solution at large amplitudes.

## Why replacing the parent with a free wave can fail

A forcing pulse switches on and off. A second pump may arrive while it is still acting. Keeping only radiation exactly on the null cone loses part of that response. In a [finite-delay calculation](Forward.md#finite-delay-at-a-fixed-angle-crossing), the real part of one scaled reading contains −2515.36 from half the shell jump and −2149.80 from the principal value. Reverse the delay and the principal value becomes +2272.28. Timing changes the cancellation substantially.

For the exact signed coefficient let P be the first three momenta summed and ρ the length of their spatial sum. The tested [harmonic Einstein recursion](Resonance.md#from-the-metric-to-the-source) has multiplier

    B + F / [ρ² − (P₀−i0)²].

B contains every contribution with the parent metric coefficient set to zero, including the connection terms at that mask. F inserts the entire parent residual into the next cubic calculation. There is no transverse projection between the two. The outer retarded wave contributes −iπ after frequency weighting. In time the intermediate inverse is the causal kernel sin(ρt)/ρ for t>0. Integrating the absolute value of the pole in frequency would give infinity.

### Accounting for every tensor term

We need costs that still allow time ordering. Write a multiplier as a sum of products, one bounded factor per incident or test leaf. Charge the sum of the products of their suprema. These costs add under addition and multiply as upper bounds under products. Take the unit direction of each two-component spectrum pointwise, leaving its scalar length as the input to the estimates below.

An entry ij of a spatial transverse traceless tensor costs at most √(1−nᵢ²)√(1−nⱼ²). This follows by squaring and adding the corresponding plus and cross basis entries. The dual test has an extra factor 1/2. On a ball of radius w replace |nᵢ| by max(0,|nᵢ at center|−2w). On a subtotal of m incident leaves with central four-vector q each component changes by at most mr in this product representation. The change in the Minkowski square therefore costs at most

    Δ = 2mr Σ|qᵢ| + 4m²r².

For every proper inverse except the intended subtotal, |q²|−Δ exceeds 1/5. Its geometric series costs at most 1/(|q²|−Δ). The three-leaf composite still counts as three in the second residual. The [integer calculation](../experiments/resonance/two_crossings.py) uses the [metric, connection, Ricci and gauge recurrence](../experiments/resonance/energy.py) with positive terms, rounding products and divisions upwards on a grid of 10⁻²².

| Receiver | Minimum of 24 margins | F cost at most | B cost at most |
|---|---:|---:|---:|
| − | 3239/12500 | 116524059 | 3234227264 |
| + | 16227/62500 | 114344247 | 3074004926 |

These large upper bounds discard many cancellations. They are costs of a separated representation, far larger than the central circular contraction of about 29.8 in magnitude.

## Estimating a causal passage

For this proof alone write each scalar free wave U with the spatially unitary factor (2π)⁻³ᐟ² and normalize its spectrum in unweighted L². The six factors and four conservation deltas then require a compensating (2π)⁵. The five incident weights together cost at most (1−r)⁻⁵. With the outer π the total prefactor is below 31000.

**A pair of waves.** If at least one radius is r and the projected group velocity difference stays above d on both balls, then

    ‖UᵢUⱼ‖₂ ≤ r / √(4πd).

The spacetime transform of the product contributes 1/(2π). Momentum conservation leaves a frequency delta in three variables. Project along the central velocity difference. The transverse area is at most πr² and the one-dimensional delta costs at most 1/d by monotonicity on the convex intersection. Cauchy–Schwarz on each fiber and integration over the totals prove the estimate.

Number the signed leaves 1 to 5 in the order above and append the reflected test as 6. Every pair inside 123 or 456 has d>1.11, hence costs at most 0.27r. Pair 12 has d>1.63 and costs at most 0.23r. A free internal wave in the ball of radius 3r, of either time sign, also pairs with leaf 3 or 5 at cost 0.27r. These gaps are checked for both rotations. Each single incident wave has supremum at most 0.14r^(3/2) by the volume of its ball. Pairing 12 and 46 and taking suprema on 3 and 5 bounds the regular spacetime integral by 0.0013r⁵.

**Separate early from late.** Put u=U₁U₂U₃ and v=U₄U₅U₆. Bisect the time line repeatedly into intervals of equal mass for the average of the two normalized time densities obtained from |u|^(4/3) and |v|^(4/3) by spatial integration. Zero products are trivial. At each split send u on the left into v on the right. All such time pairs are causal.

On this rectangle split the sine into its two frequency signs. Test the emitted amplitude from the left against any free unit spectrum in the internal ball. By Cauchy–Schwarz in spacetime its norm is at most

    ‖U₁U₂‖₂,left × 0.27r,

using leaf 3 against the internal wave. On the right use ‖U₄U₆‖₂,right and pair leaf 5 with the internal wave. The two half-wave weights add to at most 1/0.997. Sum over all splits at a single level by Cauchy–Schwarz on the disjoint left and right intervals. The total per level is bounded by 0.23 × 0.27³ r⁴/0.997 < 0.0046r⁴.

**What happens within one interval?** Factor the absolute triple as the square root of the product of all three pair magnitudes. Hölder gives ‖u‖₄⁄₃ and ‖v‖₄⁄₃ at most (0.27r)^(3/2). The [retarded sine estimate](Diffraction.md#keep-the-source-in-the-past) from L^(4/3) to L⁴ is R C²/2 < 1/2, with C⁴=3/(4π) and R=2^(−3/4)/(1−2^(−1/2)). This estimate uses the full spatial propagator. No sharp spatial projection is needed here.

After 2n levels, if a,b are the normalized masses in a remaining interval then (a+b)/2=2^(−2n). Its contribution costs at most half the product of the global norms times (ab)^(3/4). The sum of these factors over the intervals is at most 2^(−n). Thus the remaining ordered region costs at most 0.010r³ 2^(−n). The construction covers every ordered time pair once. One can first use smooth data and finite time windows. The triple norms control the tails by the same retarded bound, and the multiplier expansion is absolutely summable in these operator estimates. Density extends the result to square-integrable spectra.

### Put the costs together

For any nonnegative integer n we obtain

    C(r) = 31000 r⁴ [117000000 (0.0092 n + 0.010 × 2^(−n)/r)
                     + 3240000000 × 0.0013 r].

The smallest value here occurs at n=ceil(log₂[0.010/(0.0184r)]). This explicit estimate loses a logarithm in r relative to the [sharp fourth-power estimate](CubicBound.md) whose constant is unspecified. At r=0.001, n=10 and C=0.369234493875 exactly for the rounded majorant. Using these same 20 levels works for every smaller r.

## Who pays for the pumps?

For SI estimates take G=6.67430 × 10⁻¹¹ m³ kg⁻¹ s⁻² as fixed. Its experimental uncertainty is separate from the dimensionless bounds. The free-wave energy is E₀N² with E₀=π²c⁴L/G in these polarization and Fourier conventions. Let a be the sum of the two shared pump energies and b,c the two local sums. Within a pair the product of square roots is at most half the sum. If b≤c then 8ab≤(a+b+c)². With total pump energy E, the smaller gain is bounded by

    g ≤ C(r) a min(b,c)/(4 E₀²) ≤ C(r) E²/(32 E₀²).

The budget bound is largest when each shared pump gets E/4 and each fresh pump E/8. This division optimizes the inequality. It gives no guarantee that any field attains the bound.

| Radius | Time splits along each path | Upper coefficient | Necessary pump energy for unity at 900 Hz |
|---:|---:|---:|---:|
| 0.001 | 20 | 0.369234493875 | 5.895 × 10⁵⁰ J |
| 0.0001 | 26 | 4.781 × 10⁻⁵ | 5.180 × 10⁵² J |
| 0.000001 | 40 | 7.020 × 10⁻¹³ | 4.275 × 10⁵⁶ J |

At r=0.001 the first energy corresponds to about 6.56 × 10³³ kg. At 900 Hz, L/r is about 53,015 km and L/(rc) about 0.177 s. Delivering that energy in this time would take about 3.33 × 10⁵¹ W. The compactness 2GE/(c⁴ L/r) at that scale is about 0.184. The packets can extend over a much larger region. The comparison neither locates a horizon nor guarantees escape.

There is no controlled expansion here at the extrapolated unity energy. A large response could come from higher orders or from a different geometry. In particular [near-forward scattering](Forward.md) violates the fixed angle hypotheses. A decisive test must control those terms and distinguish a large phase shift from a regenerated propagating signal.
