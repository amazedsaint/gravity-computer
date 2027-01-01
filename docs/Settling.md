# How to restore an amplitude without ringing

A signal can arrive with the correct sign but the wrong amplitude. Correct the amplitude while keeping the two signs distinct. Then check two different requirements. Does the correction move monotonically toward the right output? Do disturbances of the internal state die away? A stable circuit can overshoot, and a clean output can conceal an unstable internal mode.

[Try the step responses](../examples/settling.html) · [Run the numerical test](../experiments/settling.py) · [Inspect the measurements from the model](../results/settling.txt)

**Result for a proposed electrical analog.** For inputs within 10% of either signed level, a reset, a held drive and unequal time constants give a monotone step in an ideal delayed two-multiplier model. After 0.5 ms the output is within 0.56% of the intended level. This does not establish a mechanism for damping or safe propagation in vacuum gravity.

## Select the variable to correct

Let f be a signed amplitude in units of the nominal level. Hold it fixed during a readout window. A real scalar output y can follow the negative gradient of a strictly convex potential

    V(y;f) = (1+f²)y²/2 − 2fy
    τ dy/dt = −∂V/∂y = 2f − (1+f²)y.

The error from equilibrium decays as exp(−(1+f²)t/τ). There is no oscillation. For the desired sign s = ±1,

    R(f) = 2f/(1+f²),       1 − s R(f) = (f−s)²/(1+f²).

Thus the slope at either target is zero, while near zero the slope is two. The law preserves a reliable sign. It cannot decide a missing or already flipped bit. A strictly decreasing potential rules out nonconstant periodic or recurrent motion within the ideal gradient stage. It says nothing by itself about escape in other degrees of freedom.

For a complex wave a radial variant 2a/(1+|a|²) preserves phase. At a unit phasor the radial derivative is zero and the tangential derivative is one. Phase, timing, polarization, frequency and spatial profile still need their own tests. The [cubic gravitational interaction](Cubic.md) transmits fractional amplitude errors at leading order.

## A physical loop with two time scales

Use the [two-multiplier circuit](Tabletop.md) with P = 4 V, c = 1+C/P, y = S/P and f = F/P. Choose 10 kΩ and 1 nF on the C branch, 10 kΩ and 10 nF on S. Time below is in slow units τ = 100 µs. With ratio δ = 0.1 and normalized delay d on the S-to-C feedback wire, the model is

    δ c′ = 2 − c − f y(t−d)
       y′ = f c − y.

This follows from the multiplier voltages and the two RC filters. The scalar gradient equation is the fast-branch limit at zero delay. The two-state system need not be a gradient flow.

Before each step clamp the buffered targets to C = −4 V, S = 0 V by switching the two capacitor nodes to −1.6 V and 0 V through isolated precharge paths. Keep the feedback history clear for at least the delay after settling. Disconnect the precharge paths at release. The theorem assumes exact initial conditions c(0) = 0, y(t) = 0 for t ≤ 0. Switches, reference power, timing and any storage of the previous answer must be provided. The 0.5 ms window excludes precharge. A continuous asynchronous cascade has no such guarantee.

## Why the output is monotone

For fixed f and constant d, eliminate c to get

    δ y″ + (1+δ)y′ + y + f² y(t−d) = 2f.

At d = 0, the rate discriminant is (1−δ)²−4δ f². Equal time constants give complex rates for every nonzero drive. In contrast, the following argument even allows a small delay.

Write g = s y′ with s the sign of f. For zero drive the output stays zero. For nonzero drive g starts at zero with g′(0+) = 2|f|/δ. Put h = exp(αt)g, extending it by zero before release. Differentiating the held equation gives

    δ h″ + (1+δ−2αδ) h′
        = [−(1−α)(1−δα)−f² exp(αd)] h
          + f² exp(αd) [h(t)−h(t−d)].

Take α = 4, |f| ≤ 1.1 and 0 ≤ d ≤ 0.05. The bracket exceeds 0.32. As long as h increases, both terms on the right are nonnegative. An integrating factor for h′ keeps h′ strictly positive at every finite time, excluding a first failure. Therefore s y increases. Since c ≤ 2 and s y′ ≤ 2|f|−s y, the output is bounded. The two first-order filter equations then give the equilibrium R(f).

For the settling time compare the delayed response with the undelayed one. Moving the delay to the right adds the nonnegative signed forcing f²s[y(t)−y(t−d)]. The zero-delay Green function is a positive multiple of the difference of slow and fast decaying exponentials. Thus the delayed signed step is at least as far along and still cannot overshoot. For 0.9 ≤ |f| ≤ 1.1, the undelayed rates are

    λ± = [1+δ ± √((1−δ)²−4δ f²)]/(2δ).

The smaller exceeds 2, and λ₊/(λ₊−λ₋) is below 1.5. The zero-initial-velocity step leaves a relative residual at most 1.5 exp(−2t). At t = 5 the total signed error is bounded by

    0.01/1.81 + 1.5 exp(−10) < 0.0056.

If the next identical stage receives the held result and resets correctly, any additional normalized amplitude error of at most 0.0944 keeps the signal within the same input band. This is an invariant interval for restorer stages alone. Gain or mixing between them must be included separately.

## What if the internal state is perturbed?

Compare two solutions with the same bounded f(t) and the same prescribed delay d(t) ≤ 0.05. Write u,v for the differences in c,y. With W² = δu²+v²,

    (W²)′/2 = −u²−v² + f u [v(t)−v(t−d)].

For zero delay the cross terms cancel even when the drive varies. For a delay let M be the maximum of W during the last 0.05 time units. Once this window is inside the evolution, |v′| ≤ √(1+k²) W with k = 1.1/√δ. Hence

    D⁺W ≤ −W + b M,       b = 0.05 k √(1+k²).

The estimate at W = 0 follows from the norm of the delayed forcing. Since 0.3 + b exp(0.015) < 1, an exponential envelope with rate 0.3 cannot have a first upward crossing. Start it at the maximum W over the first window. This proves incremental exponential stability even when the control varies. A bounded additive rate disturbance of weighted size η gives an asymptotic error floor at most η/(1−b) by the same comparison, provided the delay-difference bound includes any disturbance in v′. Specifically, for an additive rate vector of norm at most η, use the effective forcing η(1+0.05 k) in this formula. Contraction applies to identical external drives. It does not eliminate deterministic ringing caused by switching.

For a larger device, let e measure useful errors and z measure all modes that can return to the signal. A sufficient two-block test is

    D⁺e ≤ −λ e + a z,        D⁺z ≤ −μ z + b e,
    λ, μ > 0,    a,b ≥ 0,    ab < λ μ.

Choose w > 0 with wb < λ and a < wμ. Then e+wz decays on the region where the bounds hold. The norm must control the relevant physical continuation criterion to rule out blow-up. A return estimate for sampled gates must include possible transient growth between samples. Radiated history can leave the region without contracting, provided its return coupling is bounded. No such estimate for the full Einstein evolution is established here.

## Reject a design that only looks stable

- At f = 1 and equal RC times with zero delay the first peak is 1+exp(−π) ≈ 1.04321. The circuit is stable and still rings.
- Start at equilibrium f = 1 and switch directly to 1.1. Then y′(0+) = 0.1 although the new target is 0.99548. The output initially moves the wrong way despite real negative poles.
- In the [numerical record](../results/settling.txt), classical RK4 with delayed Hermite interpolation tests 402 drives on three meshes, including both signs. Its finest mesh gives maximum rail error 0.005554 and a positive minimum directed increment. Six delayed trajectories also agree to within 3 × 10⁻⁹ in normalized output with a direct Fourier inversion of 2f/{s[(1+δs)(1+s)+f² exp(−ds)]} on Re(s) = 1. The comparison uses period 32 and 122,880 frequency samples. It is a numerical check. The [SDK](../gravity_computer/settling.py) independently evaluates the analytic zero-delay step. [Lean](../formal/Settling.lean) verifies the finite identities and rational comparisons. The delay proof is analytic.

For the bench test measure both capacitor states and both rail currents. Characterize the delays and gain curves with the loop open. Release from reset, hold each drive for 500 µs and sample at ≥10 MS/s. At P = 4 V the ideal rail-error ceiling is 22.4 mV. Resolve 2 mV or better and record any reversal exceeding the measurement uncertainty. Include the two failure controls and test actual loads. Repeat with deliberately imperfect precharge. Real amplifier poles, switching charge, saturation, noise, drift and actuator power lie outside the ideal proof. The circuit dissipates energy and uses an external clock. A gravitational device would need a derived coupling, an energy supply, an outgoing history channel and independent checks for collapse and causal accessibility.
