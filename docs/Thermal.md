# Will thermal motion write a false bit?

A torsion receiver takes almost 48 seconds to complete the last part of a read. A quiet endpoint can hide an earlier excursion. We can bound the fluctuations throughout the interval using the rate at which a random trajectory crosses a threshold.

**Conditional result.** At 300 K, for the ideal viscous thermal baths defined below, the probability of leaving the thermal allowances during one 3.624-hour calculation is below 1.2 × 10⁻²². Staying inside the allowances suffices for all five writes given separate deterministic engineering limits. This very small number is a consequence of a particular Gaussian model. It is neither a measured error rate nor a bound on vibration, correlated forces or electronics failures.

[Explore temperature and read margin](../examples/stability.html) · [Thermal paths](../results/thermal.txt) · [Rational bound](../results/thermal_bounds.txt) · [Reproduce](Reproduction.md)

## The device and its two margins

Put seven wheels on a common horizontal line with 25 cm pitch. Each has eight masses alternating 450 g and 50 g at radius 10 cm, a spherical 2 kg torsion reference 25 cm overhead, and a local optical and electrical drive. A wheel at +π/8 represents one and at −π/8 represents zero. At the center of its travel a wheel receives approximately −97.23 pN m from a nearest one, with sign reversed for zero. Add +97.23 pN m. The sign of the total implements NAND. The near-field force law, optical transfer and error terms are derived in [the moving-frame analysis](Yaw.md).

~~~text
prepare       1   U   A   1   B   V   1
parent                    P
children              L ← P → R
loaded outputs   ¬L ← L       R → ¬R
~~~

P = NAND(A,B). The children compute NAND(U,P) and NAND(P,V). Further receivers use the two outer ones. Hold all other wheels under power during each operation. A phase lasts 34 units of τ = √(I/K) = 47.9583 s, with I = 0.023 kg m² and K = 10⁻⁵ N m/rad. Prepare, sense and write three times, then clear. There are eight phases, 272 time units and five final read intervals of length one. Each reference spin inertia is 0.002 kg m², and the frame inertia excluding local spins is 10 kg m².

Separate the physical motion into a free random part and a forced part. Require two events.

1. Each of the seven free wheel angles remains within 1 µrad of zero throughout all 272 units.
2. For each receiver the free wheel angle minus its local free reference angle stays within 0.075B during the final unit of its sense phase. Here B = 9.723 µrad, so the allowance is 729.225 nrad.

These control different errors. The first bounds changes in gravitational torque from actual moving masses. The second bounds the optical read. Measurement error still has its own 0.02B allocation.

## Coupled thermal mechanics

Write q in the order of seven wheel angles, seven bob angles, then yaw. Local angles are measured against the frame. In dimensionless units let m be the column of local inertias divided by I and J = 10/I. The kinetic energy divided by K is half the quadratic form in q′ with matrix

    M = [ diag(m)       m     ]
        [   mᵀ       J + Σmᵢ ].

Let ω be one on wheels and independent constants λᵢ in [0.9999,1.0001] on bobs. Use diagonal spring and damping matrices L and C with local entries mᵢωᵢ² and 2mᵢωᵢ and yaw entries 0.01J and 0.05J. The normalized bath energy is a = kBT/K. Assume passive viscous loss and independent classical white torque sources in the relative damping coordinates with covariance 2a C per time unit. This is the fluctuation–dissipation model. Applying it to active feedback damping requires separate justification.

    dq = p dt
    M dp = (−Lq − Cp + f) dt + √(2a C) dW

Local drive and gravity enter f. The base component vanishes by rotation symmetry for internal torques. The free process solves this equation with f = 0 and stationary centered Gaussian initial data of covariance

    Σ = a diag(L⁻¹, M⁻¹).

To check stationarity, write the drift matrix as A and the noise covariance after multiplying by M⁻¹ as Q. Block multiplication gives AΣ+ΣAᵀ+Q = 0. Positive springs and damping give stability by the mechanical energy identity. The local block of M⁻¹ is diag(1/m) plus a matrix with every entry 1/J. Common yaw velocity therefore cancels in a differential read.

**Initialization matters.** Start the free process in this distribution and the forced process from rest. Their sum solves the full equation when the forcing uses the actual sum, including the feedback state and all pair forces. The forced part is random and depends on the free path. The deterministic convolution estimates apply to each realized forcing without assuming independence. A system equilibrated with interacting masses already present could have different initial data. That preparation requires a measured or bounded initial offset and prehistory.

## Why both guards suffice

Keep the [mechanical and readout hypotheses](Yaw.md). They include a rigid frame, critical damping, the stated rate range, extra sensing torque ≤ 0.15 times the bias torque and hold or clear error ≤ 0.00025 rad. The forced angle after 17 neutral units is below 0.000679 rad, with held error below 0.000925 rad after 34. Adding 0.000001 leaves both within the 0.0007 and 0.001 limits used to evaluate the forces. Before the first possible guard violation these bounds close by induction.

The deterministic signed read exceeds 0.7544B throughout each final unit after both the 0.02B mismatch and 0.02B measurement allocations. Subtracting the separate 0.075B thermal guard leaves more than 0.6794B. Use 0.675B for the electrical calculation. Let h be voltage in 51.7 mV units. Its target while tracking is 500 erf(1000√2 tan(2q_read)) clipped to ±20. Require a bounded target even if the beam is lost before the final unit. Allow target error 0.2 and feedback offset 0.1. Starting at signed h ≥ −21, ten time constants give

    u = 2000 · 1.414 · 0.675B
    g = 500 · 1.128 (u − u³/3) − 0.2
    h_signed ≥ g − (g+21) exp(−10) > 10.26.

This uses the integral lower bound for erf and tan(x) ≥ x on the positive read range. On switching to the target 16 tanh(h+δ), signed h ≥ 10 is invariant. The level command (π/8)tanh(h+δ) then misses saturation by less than 0.786 exp(−19.8) < 10⁻⁸ rad. That is within the assumed force envelope. The [rational checks](../experiments/yaw_bounds.py) verify these inequalities. This reasoning uses the spare latch margin. It does not increase the optical error specification.

For a pair of finite detectors, the same two thermal guards bound the individual spot positions as well as their difference. The [photocurrent calculation](Readout.md) derives the tracking voltage directly for that design. It requires separate evidence for alignment, calibration and amplifier recovery.

The positions alone do not bound the motion during an exposure. The [velocity calculation](Speed.md) follows the mechanical mirrors between samples and tests the resulting shutter error with photon counts.

## A bound between samples

For the free wheel process, variance is a and the ratio of RMS derivative to RMS angle is √(1+I/10). For the differential process at one site,

    σ² = a [1 + 11.5/λᵢ²],       ρ² = (1+11.5)/(1+11.5/λᵢ²).

Hence ρ ≤ 1.0001. The worst differential RMS at 300 K is below 71.962 nrad. At exact matching its normalized autocorrelation is (1+|t|) exp(−|t|), obtained from the critically damped equation with initial correlation one and derivative zero.

For a stationary unit-variance differentiable Gaussian process, value and derivative at one instant are independent by zero covariance. At positive threshold z the normal density times the mean positive derivative is ρ exp(−z²/2)/(2π). Integrating gives the expected number of upcrossings by Rice's formula. The free trajectories have continuous velocities and bounded one-time densities, so tangencies at a fixed level have probability zero. Count both signs and include the starting tail. For duration D the exit probability is at most

    U(z,D,ρ) = erfc(z/√2) + Dρ exp(−z²/2)/π.

Sum seven whole-word terms and five read terms. Neither independence of reads nor discrete sampling is needed. At 300 K the wheel guard exceeds 30 standard deviations and the read guard exceeds 10.13. With ρ < 1.01, π > 3 and the Gaussian tail below exp(−z²/2)/z, a [positive rational sum](../experiments/thermal_bounds.py) for the exponential gives a total below 1.2 × 10⁻²². The floating calculation gives about 9.96 × 10⁻²³. The SDK caps standardized thresholds at 30 for conservative numerical evaluation. The browser uses the looser analytic tail bound.

For n scheduled words multiply the five-window term by n and replace 272 by 272n in the seven wheel terms. This controls the thermal event under continuous operation. All other assumptions, including the powered holds, reload and absence of drift, still have to last for the run. A signal that survives the clock can still lose its logical history on clearing.

## Numerical and physical tests

The [30-state simulation](../experiments/thermal.py) computes the exact free-step covariance Σ−ΦΣΦᵀ with Φ = exp(AΔt). A separate block exponential integrates the covariance directly. A Lyapunov solve reproduces the Gibbs covariance. The largest relative discrepancy is below 6 × 10⁻¹⁵. Paired Gaussian increments are combined as Φξ₁+ξ₂ so all step sizes see the same free process. Nonlinear forces use a midpoint prediction. At steps 1/4, 1/8 and 1/16, all 80 writes pass. Maximum voltage differences fall from 0.00967 to 0.00288 normalized units. Removing intersite gravity spoils 36 writes. Multiplying noise and free initial data by 100 spoils 12. This last test is an artificial disturbance. A small sample cannot measure the rare-event bound.

**Smallest test.** First suspend one wheel and one bob. With drives disconnected, log both angles, base yaw, tilt and temperature for at least 24 hours. Sample at 2 Hz or faster with antialias filtering. The predicted differential correlation falls to 2/e at lag 47.96 s. Check the fitted correlation and the independently measured thermal scale. For matched damping the two-sided angular-frequency spectrum defined by covariance Fourier transform is 4τσ²/[1+(Ωτ)²]². Compare integrated noise after accounting for the instrument transfer and estimate uncertainties from blocks longer than the correlation time. Fit common acceleration rejection with externally injected yaw. Repeat with the drive active. Narrow lines, excess low-frequency power, unmodeled gain or non-Gaussian tails invalidate extrapolation from the bath model.

Then add a real source under the [blinded contrast and sham protocol](Controls.md). The 25 cm and 30 cm triple-reversal predictions are −72.07 and −12.04 pN m. Use independent tilt, electrical and temperature monitors before connecting the two loads. A single quiet trace cannot establish force attribution or a ten-standard-deviation tail. See the [planning budget](Torsion.md#first-laboratory-test) for the two-balance platform. The reference suspension and its additional optical path need separate fabrication quotes.
