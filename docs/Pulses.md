# Finite pulses through two- and three-stage optical NAND gates

**Can both outputs drive another gate on a fixed clock?** With a flat pulse and four simultaneous propagation disturbances, the three-stage design passes all 16 two-child trials and the two-stage design passes seven. A Gaussian fails at least 15 trials in both designs even with the disturbances turned off. Both shapes give the correct logic signs. The difference lies in the waveforms that reach the children.

Run the [NumPy experiment](../experiments/parametric/pulses.py) offline from the repository root and compare with the [recorded results](../results/pulses.txt).

```sh
python3 experiments/parametric/pulses.py
```

## Propagation model

The [coupled-wave equations and experimental context](ParametricSources.md) motivate this classical model. The signal s and second-harmonic pump b are complex, power-normalized fields. Distance z absorbs the quadratic coupling and field scale. Retarded time t follows the signal in units of a pulse's 1/e field half-width. The pump phase convention puts the mismatch in its linear evolution.

    ∂z s = b conjugate(s) − i(d/2) ∂t²s − (α/2)s
    ∂z b = −s² − w ∂t b − i d ∂t²b − (α/2 + iμ)b

For a section of length L, wL is pump delay relative to the signal, dL and 2dL are the accumulated signal and pump dispersion coefficients, and μL is the mismatch in radians. Common power transmission is exp(−αL). The assumed dispersion ratio of two and equal loss rates are modeling choices. All sections and gates share the same coefficients.

In each trial the common field envelope is T(t) = exp(−|t|ᵐ). Bit 0 launches +T and bit 1 launches −T. The desired sign Y is +1 only for two negative signs. Every gate in a fork uses the same design. The two-stage gate operates as follows.

1. Combine two signal inputs x, y and a fresh reference into −(x+y+T)/√3.
2. Launch a real pump 2.75T, propagate for 0.65 and transmit 0.22 times the **signal field** to the next section.
3. Launch a fresh real pump 1.33T and propagate for 1.21. Send s/√2 to each branch of a balanced splitter.

The [three-stage design](ExactSwitch.md) uses the same combiner and balanced output splitter. It passes the full signal between sections. Each section starts with the specified real harmonic coefficient times T. The first harmonic starts at zero and evolves with the signal.

| Section | Harmonic coefficient | Length |
|---|---:|---:|
| Equalize | 0 | 1.14051899445142 |
| Cancel | 0.291962481300805 | 2.11126645471947 |
| Supply | 4/3 | 1.24645048028046 |

The code computes these constants independently. It solves 1 − sinh²(v) − 2v tanh(v) = 0 by Newton iteration from v = 0.5, with λ = sinh(v) in the design equations. The displayed lengths are rounded. Exact cancellation refers to nominal single-mode data at fixed supplies. In the wings the harmonic and signal are both weaker. These designs also have different total interaction lengths, about 1.86 and 4.50. Holding the propagation coefficients fixed puts the longer design through more integrated loss and dispersion.

The unused combiner modes, rejected signal and residual pumps do not enter subsequent sections. Each child receives the actual parent output and an independently selected partner ±T, with its own reference and pumps. All four parent inputs and all four partner pairs give 16 trials. Identical deterministic paths reuse the same calculation. The interconnect is ideal, with a common carrier phase and clock. There is no waveform fitting, delay adjustment, filtering or post-split gain.

## What counts as a usable waveform?

For each emitted field S measure the error over **all complex samples**, including the wings, with a unit-peak target.

    error  = ‖S − Y T‖₂ / ‖T‖₂
    margin = Y Re⟨T,S⟩ / ‖T‖₂²

The 0.064 error limit is an engineering benchmark for this experiment. It is separate from any scalar error bound. A fork passes if the parent and both children meet the limit. The sign test only requires a positive margin at all three gates. The archive reports worst errors, smallest margin and maximum absolute child sample error under `peak`.

Two controls score the children alone against unchanged expected signs. **Direct** substitutes ideal signed target pulses for the parent fields. **Blocked** supplies zero on both parent links while preserving both partners, all references and pumps. A blocked gate with partner −T starts at zero signal because the reference cancels it. It stays at zero in this noiseless classical model. With both partners +T the desired child signs are always negative, so four trials can pass even with the links blocked.

## Two-stage results

| Pulse and propagation | Worst parent error | Worst child error | Forks passing | Direct | Blocked |
|---|---:|---:|---:|---:|---:|
| Gaussian, m = 2, ideal | 0.264676 | 0.359558 | 0/16 | 0/16 | 0/16 |
| m = 16, ideal | 0.080905 | 0.111748 | 0/16 | 1/16 | 4/16 |
| m = 32, ideal | 0.056789 | 0.078265 | 7/16 | 16/16 | 4/16 |
| m = 64, ideal | 0.040420 | 0.055362 | 16/16 | 16/16 | 4/16 |
| m = 64, gentle | 0.043352 | 0.058079 | 16/16 | 16/16 | 4/16 |
| m = 64, combined | 0.053500 | 0.067637 | 7/16 | 16/16 | 4/16 |

The ideal case sets w, d, α and μ to zero. The gentle case uses (0.005, 0.0001, 0.02, 0.03) in that order. The combined case uses (0.01, 0.0002, 0.05, 0.05). Each combined coefficient in isolation passes all 16 trials for m = 64. Raising just one coefficient with the others zero to w = 0.025, d = 0.0006, α = 0.08 or μ = 0.10 gives 7/16. These are sampled operating points. They do not establish monotone thresholds or a simultaneous tolerance box.

All 14 sampled two-stage cases pass every sign test. Yet even in the gentle case a child has a sample error of 0.407079 relative to unit peak. A flat central region can dominate an integrated score while the edges distort. In the ideal case each temporal slice evolves independently, and the pulse wings have weaker pumps as well as weaker signals. This explains why a calculation at the peak alone misses a failure mode. A steeper edge also needs more bandwidth.

## Three-stage results

The same propagation cases and pulse targets give the following scores.

| Pulse and propagation | Worst parent error | Worst child error | Forks passing | Direct | Blocked |
|---|---:|---:|---:|---:|---:|
| Gaussian, m = 2, ideal | 0.087601 | 0.134112 | 1/16 | 1/16 | 4/16 |
| m = 16, ideal | 0.024470 | 0.037224 | 16/16 | 16/16 | 4/16 |
| m = 32, ideal | 0.016948 | 0.025766 | 16/16 | 16/16 | 4/16 |
| m = 64, ideal | 0.011857 | 0.018022 | 16/16 | 16/16 | 4/16 |
| m = 64, gentle | 0.031029 | 0.032360 | 16/16 | 16/16 | 4/16 |
| m = 64, combined | 0.057712 | 0.058487 | 16/16 | 16/16 | 4/16 |

Even in the passing combined case the largest absolute child sample error is 0.287712. Changing only α to 0.08 with all other coefficients zero gives 1/16 for m = 64, compared with 7/16 for the two-stage design. With only d = 0.0006 the three-stage design passes 9/16 at a worst child error of 0.076279. All 14 three-stage cases pass every sign test. These counterexamples limit what can be inferred from nominal exactness and from the relative performance at a single operating point.

## Numerical checks and scope

The code uses symmetric split steps. Each linear half step multiplies Fourier modes by the exact exponential of the linear rate. A simultaneous fourth-order Runge–Kutta step updates both fields in time between the half steps. There are 32 steps per section and 1,024 equally spaced periodic samples on [−2,2), widened to [−8,8) for the Gaussian. In the three-stage d = 0.0006 case, dispersed tails require [−4,4) with 2,048 samples at the same spacing. Doubling that window again changes the fields by 1.03 × 10⁻⁸ in target-relative norm. The checks include a freely propagating pump mode, a phase-matched Fourier pair and a real closed-form solution for every ideal parent, child and blocked waveform.

    R² = s(0)² + b(0)²
    s(L) = s(0) / [cosh(RL) − (b(0)/R) sinh(RL)]

At R = 0 the solution stays zero. The nonlinear terms cancel in the derivative of |s|² + |b|². Dispersion and walk-off integrate to boundary terms and mismatch contributes zero real power. The periodic integral therefore falls by exp(−αL). The maximum relative residual within propagated sections was 5.81 × 10⁻⁸ for two stages and 4.05 × 10⁻⁸ for three. A zero initial energy is checked for exact zero output separately. This check excludes the couplers and fresh energy supplies. The largest relative field norm on the outer tenth of the window was 1.22 × 10⁻⁷ and 2.77 × 10⁻⁷ respectively.

For the two-stage gentle and combined cases, doubling the temporal samples changed the fields on shared samples by less than 4 × 10⁻¹¹ in target-relative norm. Going from 32 to 64 steps changed them by less than 8 × 10⁻⁶. A further doubling reduced the difference by about four. At 128 steps the worst child errors were 0.05807927 and 0.06763825. The archive also checks a doubled window at fixed spacing and the stronger dispersion case.

For the three-stage gentle and combined cases the corresponding sampling changes were below 6 × 10⁻¹¹, and the changes from 32 to 64 steps were below 1.6 × 10⁻⁵. At 128 steps the worst child errors were 0.03235943 and 0.05848642. All refinement runs preserved the pass counts.

This is a two-level simulation of prescribed material-wave dynamics. It leaves deeper cascades, pulse synthesis, higher modes, parasitic conversion, spontaneous emission, timing jitter, interconnect loss and independent pump or reference errors untested. Mapping these numbers to a device requires measured coupling, dispersion, loss and pump bandwidth. No vacuum gravitational interaction is derived here.
