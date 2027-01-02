# When should a wave receiver open?

Two detectors can count different amounts of energy in the same pulse because one opens a little later. That matters when we try to interpret the large forward phase in gravitational scattering. A common time shift disappears from a full-record energy integral. It can survive in a finite exposure.

**Four early timing measurements suffice to remove the leading translation from the first variation of a finite exposure across a one-milliradian field.** One shared trigger generally fails. The four timings come from prescribed pilot pulses in the probe. The calculation charges their energy and assumes a receiver that resolves direction and receives all four readings in time. It does not create a physical splitter or a gravitational clock.

[Combine four readings](../examples/suspension.html) · [SDK](../SDK.md#time-a-finite-window) · [Angular and temporal checks](../results/pilots.txt)

## A term that moves the whole pulse

Use the cubic vacuum channel S+H=D+R. The pump P lies in a spatial momentum ball of radius r=0.002 around +z. The probe h lies around −z. Use lab phase exp(i(ωτ+p·x)) with τ=2πf₀ times physical seconds, ω=|p| and n=p/ω. The [forward calculation](Bright.md#which-part-diverges) cuts off (S−D)² below η. For smooth compact spectra the divergent part of the field is

    −iω a(n) log(1/η) h,     a(n)=2π²(U−n·M),
    (U,M)=∫ ω² (1,n) |P|² d³p.

The factor iω differentiates the time waveform. Thus the leading response of the directional intensity I(τ,n) is −a(n)∂τ I times the logarithm. This is an infinitesimal delay. The derivation concerns the coefficient at zero perturbation for each cutoff **before** taking the limit. A finite shift growing without bound is outside the expansion.

For an exposure from l to u, the coefficient of the logarithm in the change of collected energy is

    ∫ a(n)[I(l,n)−I(u,n)] dΩ.

This is the precise test for a fixed window. A single global clock can work for matched endpoints or special data. For a moving window with the same predicted shift b(n) on both endpoints, replace a by a−b. Matching b=a on every target ray works for any pulse shape.

## How the four pilots supply the time

~~~text
             ring at 120°                 Four early threshold crossings
                   o                                ↓
                              o at 0°      broadcast the four time offsets
                      • pole                        ↓
                   o                       open each target window
             ring at 240°                 at its own predicted time
~~~

For each pilot choose a circular patch of angular radius ρ≤0.1 mrad. The central patch points down −z. The other three centers lie at polar angle α=1 mrad about −z. Their azimuths are 0°, 120° and 240°. The target uses the remaining directions θ≤α. The windows refer to energy flux with spatial directions kept separate.

Trigger on the first rising crossing of a prescribed intensity in each pilot patch, with nonzero slope. For a small intensity change δI at nominal crossing τⱼ the crossing moves by

    δτⱼ = −∫patch δI(τⱼ,n) dΩ / ∫patch ∂τ I(τⱼ,n) dΩ.

The translation contribution is the average of a(n) with weights proportional to the local slopes. For uniform slopes, the mean direction over a circular patch with axis nⱼ is μ nⱼ, μ=(1+cos ρ)/2. Integrate cos θ against sin θ to see this. For the smooth-spectrum argument take the pilot amplitude flat across the measured patch with a smooth taper outside it. Keep the tapers disjoint and away from the target. With nonuniform slopes one must measure the actual moments or the cancellation can fail.

The four leading delays are samples of one affine function at μ nⱼ. For a target (θ,φ) set

    t = (1−cos θ/μ)/(1−cos α),    v = sin θ/(μ sin α),
    w₀ = 1−t,     wⱼ = [t+2v cos(φ−φⱼ)]/3    on the ring.

Use b=Σ wⱼ δτⱼ for the time adjustment. The weights sum to one. The three ring directions in the transverse plane sum to zero and their outer products sum to 3/2 times the identity. Consequently Σ wⱼ μ nⱼ=n. The logarithmic delay cancels pointwise, while the regular part of the pilot response remains in the reading. With smooth data the subtracted field converges uniformly on the compact cap, so the derivative of this finite-window measurement has a limit.

Four scalar linear samples are also necessary to reconstruct **every** such affine shift on an open field. The functions 1,nₓ,nᵧ,n_z are linearly independent there. Pump moments span four dimensions because four small angular patches can have affinely independent means with independently variable positive weights. Fewer samples leave an undetermined perturbation even locally among those pumps. Restricted pump families, matched endpoints and single targets can need less information.

Negative weights combine timing offsets, never energy. Give the pilots enough lead for local discrimination, propagation to the target receiver, computation and jitter, even at the earliest permitted opening. A true implementation requires synchronized receiver references, calibrated paths and bounded channel latencies. Information delivered after the window cannot set its start.

## Why estimating a direction is easier than recovering the pump

For ρ=0.1 mrad the matrix with rows (1,μ nⱼ) has condition number about 9.24 million. Its nearly parallel rows make it a poor way to infer U and M. Predicting a nearby delay is much better conditioned. For example, at θ=1 mrad, φ=60°, the weights are approximately (0.005,0.665,0.665,−0.335). Synthetic offsets (1,2,3,4) ns give 1.99 ns.

For all target directions the sum of absolute weights is below 1.671 and the Euclidean norm is below 1.006. To verify this, set u=sin θ/sin α, e=0.005001 and f=0.000000003. Half-angle identities and μ≥1−ρ²/4 give

    u²−e ≤ t ≤ u²,       u ≤ v ≤ (1+f)u.

Indeed (1−cos θ)/(1−cos α)=u² cos²(α/2)/cos²(θ/2), and the loss from μ is at most (1−μ)/(μ(1−cos α)). The central weight is nonnegative. If one ring weight is negative its magnitude is at most (2v−t)/3. If two are negative their combined magnitude is at most (2v−2t)/3. All three together cost at most e. Use 2u−u²≤1 and 2u−2u²≤1/2. Twice the maximum negative mass plus one gives the first bound.

The squared norm is (1−t)²+t²/3+2v²/3. At t=u²,v=u this is 1−4u²(1−u²)/3. Changing t and v adds at most 2e+4e²/3+2(2f+f²)/3. The [rational checks](../experiments/resonance/pilots.py) establish the two ceilings. Direct integration over the four patches and 6060 sampled targets gives maxima 1.670000002 and 1.005004147 rounded upward.

## Try to break the clock

Use x=0.001τ and a normalized intensity sinc²(x−π/2)/π with sinc y=sin(y)/y. Trigger at x=0 and read a target over [0,π/2] in its own local pulse coordinates. At 900 Hz this lasts 0.27778 s. Pilot pulses have the same profile but arrive earlier. For the test prescribe the infinitesimal delay in x as ε[1−n·(0.001,0,0.999999)]. At θ=0.8 mrad, φ=35°, the [numerical experiment](../results/pilots.txt) integrates each patch, finds the crossings and differences the target integrals.

| Clock | Predicted energy derivative per unit target energy | Central difference at ε=0.002 |
|---|---:|---:|
| Fixed | −0.378607123 | −0.378605694 |
| Central pilot alone | 1.84159 × 10⁻⁷ | 1.84159 × 10⁻⁷ |
| Four pilots | 0 | magnitude below 2 × 10⁻¹² |

This isolates the translation term. The sinc pulse has hard spectral edges. The smooth forward expansion is a separate argument. The estimate below uses only a difference known to converge in the energy norm even with these sharp edges.

## Pay for the reference and bound the energy difference

Let B=‖ωh‖₂ and E₀=πc⁵/(2Gf₀). Normalize the directional waveforms so the sum of their squared space-time norms is B². With the unitary time transform this amounts to using ω²h in radial frequency and including the square root of the frequency Jacobian in x. Allocate B²/8 to each pilot and B²/2 to the disjoint target. Take the sinc profile above, with incident bandwidth |(ω−1)/0.001|≤1 and zero field beyond the active directions. Even at 1.1 mrad all incident modes fit in the probe ball. The gate model assumes an angularly resolved array. No independent energy is supplied to the trigger by fiat.

Move the pump by 30,000 km between words. At 900 Hz with 1.431 × 10¹⁹ J in each beam, the [translated field estimate](Bright.md#first-bound-the-change-relative-to-the-probe) bounds the whole response difference Y by √2 times the SDK's smaller-port bound, in units of B. Here the two pump moment vectors agree, so there is no logarithmic difference even before timing correction. We ask how sensitive the reading is to the finite difference including pilot motion.

By the [frequency inequality](Transfer.md#why-the-frequency-change-costs-two-powers-of-width) the change in ω is at most 2r²(1+r)/√(1−r²). Thus Y has envelope bandwidth b<1.0081 in x. Evaluation at a time costs at most √(b/π) in L² norm by Cauchy–Schwarz in frequency. The normalized pilot intensity and slope at the crossing are 4/π³ and 16/π⁴. Hence a pilot of norm Bⱼ gives

    |δxⱼ| ≤ (π²/4) √b ‖Yⱼ‖ / Bⱼ.

For target norm Bₜ, the integrated absolute difference of endpoint intensities is at most Bₜ²/π by the same evaluation inequality on each ray. The direct energy interference is at most 2Bₜ‖Yₜ‖. Apply the Euclidean weight bound to the timing term. Combining the two disjoint contributions by Cauchy–Schwarz gives

    |δE| / (E₀ B²) ≤ √[2 + b π² (1.006)²/8] ‖Y‖/B
                      < 3.661 × 10⁻²⁹.

This is below 5.238 × 10⁻¹⁰ J. A common window error of only 6.84 × 10⁻²⁹ seconds would produce a comparable first-order change for the specified sinc target. Its normalized slope per second is 0.9(1−4/π²). This comparison concerns differential timing systematics. A ceiling is no promise of detectable signal.

The calculation covers the selected cubic channel and the timing functional at first order. It leaves pulse preparation, the response of matter and clocks, other signed interactions, the nonlinear remainder and the delivery of two restored gravitational fields open.

## How much of each pilot reaches the array?

Restricting directions makes the timing pulses wide. A [finite planar receiver](Collector.md) gives a quantitative test of the directional assumption. The answer depends on what fraction of each pulse the trigger needs and how quickly readings must reach the target.

With known coherent pilots, one [four-channel measurement](Array.md) can recover the affine delay from the complex field at each frequency. It changes the illumination to disks uniform in transverse wave vector and assumes isolated pilots. The remaining question is how much timing precision survives a causal measurement when the target is present.
