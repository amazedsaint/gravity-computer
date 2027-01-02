# What happens when the absorption fronts reach a receiver?

A gravitationally shifted optical probe can reach a mechanical receiver while the receiver itself is moving. A small disturbance at the optical arrival does not suffice. The [powered readout](Impulse.md) samples the displacement about 3.18 µs later. The change in the source mass keeps driving it in the meantime.

[Independent quadrature](../experiments/resonance/recoil_check.py) · [Raw results](../results/recoil_check.txt) · [Axial response](../gravity_computer/recoil.py)

A [finite free arm](Radar.md) includes the returning light and central clock for paths clear of the fronts. A small angular asymmetry can dominate the circular answer. The damped response on this page is a separate local model.

## Keep all the endpoints

Use the [balanced emitter](Emission.md) at z = D with s = 0. Measure time T as ct in metres. Each active unit sends energy E in both axial directions at T = −D. At T = D the pulses hit resting targets of rest energy E at z = −D and 3D. Each outgoing target has energy 2E and velocity c/2 directed away from the observer. Subtract the inactive configuration. Work to first order in G and average the free radial and tangential strains for a small transverse separation at Z = 10 m on axis, inside a hollow circular source. Use A = 4GE/c⁴.

For a target at longitudinal distance b from the observer write w = T−D. A straight outgoing leg of signed energy kE and receding speed βc has

    R = √(b²+d²),     Q(t) = √[(b+βt)²+(1−β²)d²],
    h_tt/A = k(1+β²)/(2Q(w)),    h_xx/A = k(1−β²)/(2Q(w))

after w = R, zero before. Here d is the transverse distance from a cell of the ring. The retarded Green denominator is Q and the trace term distinguishes the two coefficients. Since h_tx vanishes, integrate ∂x h_tt/2 twice, including the derivative of the turn-on time. The coordinate displacement divided by A equals the transverse separation vector times

    C = −k(1+β²)/4 × [(w−R)/(R Q(R)) + (1−β²) ∫[R,w] (w−t)/Q(t)³ dt].

The trace mean per A is C + d ∂d C/2 + h_xx/(2A). For a circular ring this also equals either transverse component at the center. The numerical experiment compares quadrature against a closed primitive from Q″ = β²(1−β²)d²/Q³, differentiating with a complex step off the fronts. The first term in brackets is essential.

## Thin-ring limit after averaging

For the emission contribution let a = D−Z and u = T+D. After u = a the mean per A tends to (u²−a²)/(4a³). This follows by averaging the two transverse directions before sending the radius to zero. An actual point beam through a detector would not implement this limit.

For absorption at b = D+Z or 3D−Z add three signed legs, (k,β) = (2,1/2), (−1,0), (−1,1). They are the recoiling target, removal of the resting target and termination of the incoming null leg. In the limit the proper strain per A from each is

    k [2(1−β²)−(1+β²)(x²−1)] / [8 b (1+βx)],    x = w/b ≥ 1.

Their sum is (x−1)²(x+1)/[8b(x+2)]. It has neither a jump nor a slope jump at x = 1. Before arrival it is zero. The corresponding acceleration in T is

    1/(4b³) − 9/[32(b+w/2)³] .

It is strictly positive after arrival. Thus absorber recoil cannot undo the persistent tidal acceleration from the removed source in this geometry. [Lean](../formal/Torsion.lean) checks the cleared absorption polynomial. The metric and averaging steps are analytic.

For a critical relative mode with κ = ωₘ/c, convolve each acceleration with t exp(−κt) on positive times. The emission term includes an impulse of size 1/(2a²) at T = −Z and a step of 1/(2a³). At age t = T+Z ≥ 0 its response per A is

    t exp(−κt)/(2a²) + [1−(1+κt) exp(−κt)]/(2κ²a³).

## Compare source distances

Use ωₘ = 2π × 50 kHz, length L = 1 cm, detuning distance X₀ = 3.549 nm and fixed A = 42.67 nm. Multiply the strain per A by AL/X₀. L is a normalization for the local limit. These values refer to one active control. Lag one is T = 14 + 1/κ.

| D | Critical response at T = 14 | Critical at lag one | Free at lag one | Free at lag four |
|---:|---:|---:|---:|---:|
| 100 m | 0.000197 | 0.02681 | 0.0527 | 0.788 |
| 500 m | 0.00000600 | 0.000215 | 0.000489 | 0.00554 |
| 850 m | 0.00000202 | 0.0000552 | 0.000132 | 0.00116 |

The 100 m choice fails the 0.005 budget by the first read. The 850 m choice passes this local check through the sampled reads, even for two nominal controls. The source-to-absorber span for each beam is then 1.7 km. The finite 4 cm ring was checked for free strain away from the wavefronts. The critical numbers use the thin-ring limit. A finite light transit, elastic supports, common optical force, accumulated drift over repeated emissions and nonlinear gravity still need analysis. No physical receiver or reusable emitter follows from the table.
