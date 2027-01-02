# Can a short pulse drive a slow child?

**Yes in a specified optical and mechanical model.** Let a short flash push on a mirror. A slower, independently supplied pair of laser pulses reads its displacement near the peak. Two stages restore a signed energy difference. The next two gates receive the outgoing beams, with no measurement or threshold between them.

There are two distinct results. A pulsed optomechanical NAND network closes its input tolerance in a reduced model, including a bound on reuse of the same oscillators. A proposed gravitational front end can supply its input in a scalar optical model. The front end also pulls directly on the downstream apparatus. One radial placement fails a tidal disturbance test. The restored signals are optical. No gravitational child source has been derived.

[Try the timing](../examples/impulse.html) · [SDK](../gravity_computer/impulse.py) · [Optical grids](../results/aperture_check.txt) · [Continuous cascade](../results/impulse.txt) · [Lean algebra](../formal/Impulse.lean)

~~~text
 two balanced matter decays       external coherent probe
              ↓                              ↓
     relative gravitational delays on three folded paths
                               ↓
        matched modes → Fourier combiner → three ports
                         split every port in half
                   ↙                                 ↘
          child A + other bit                 child B + other bit
           push → read → push → read       push → read → push → read
                  ↙       ↘                      ↙       ↘
              four further gates, each with its own bias and pumps
~~~

## How the finite optical packet enters

Use the [conserved emitter and falling mirrors](Emission.md). Two control levels have sum n. Each lies in [0,0.05] or [0.95,1.05]. An active unit emits two opposed pulses of 1.29115 × 10³⁶ J each. Their linearized field changes the optical paths. The annular source must be circular at each depth and time. We use the following additional **scalar relay hypothesis**.

* The beam on each mirror has a Gaussian waist w = 3 mm, intensity proportional to exp(−2r²/w²), at wavelength 1064 nm. A local radial coordinate x samples the ray delay F at radius b+x. This imposes a thin phase screen, ignoring tangential variation and wavefront deformation during reflection. Nominal b is 1, 1.5751970194 or 4 m. Static paths are compensated.
* Propagate each field by the unitary Fresnel operator over b. Stop radii of 12 mm apply at both ends. At the receiver project onto the freely propagated nominal Gaussian. Use matched polarization, fixed lossless routing and a three-point unitary Fourier transform. The [independent grid calculation](../experiments/resonance/aperture_check.py) evolves all three fields. The omitted vector optics, supports, mirror figure and alignment remain physical assumptions.
* Split **all three** Fourier ports equally on balanced beam splitters with unused inputs dark. Direct ports 0 and 1 to separate positive-force spots and port 2 to the opposing side. Each child therefore sees the same difference, including phase errors. The distinct positive modes need no coherent merger. The beams retain the count and each source retains its release history.

Write l = T−14 in metres and take a unit envelope g(l) = cos(πl/0.03)/√0.015 for |l| ≤ 0.015, zero elsewhere. This is about 100 ps wide. Model a variable optical delay D by

    √(1−D′) g(l−D) exp(ikD),      k = 2π/λ .

This is an energy-preserving envelope convention by substitution. It omits Doppler work. For a source cell of transverse offset q add the common clock term log(|q|/1 m)+(w_f−R₀)/(2R₀) to F, with w_f = T+D_source−s and R₀ the distance from the cell to the center. This follows by subtracting the free central lapse from the common return logarithm. Multiply by 4GE/c⁴ per active unit and sum over cells to obtain D. The numerical pulse integration uses the axial relative calibration with the common term of a 4 cm ring. The error estimate allows the whole annulus.

### Bounding the signed energy

On |l| ≤ 0.016 m, |x| ≤ 0.012 m, the delay length is below 3 µm in magnitude and |D′| < 10⁻⁶. In fact |F plus clock| < 32 and the total length multiplier is below 90 nm. Outside this region the temporal map may be extended monotonically since the input vanishes there. The translated envelope error in L² is bounded by sup|D| times ‖g′‖₂ / √(1−sup|D′|), by interpolating the argument. Here ‖g′‖₂ = π/0.03. Including the square root costs less than 0.0004 in total.

Remove only a common phase for the comparison. For the axial F the bounds on the radial and time derivatives are 27 and 1.1 per metre. Differentiate the formula with radial impulse written as −(T+Z−s−b)/b+b/(R+a). For example a lower radius 0.988 and a ≥ 89 bound the radial derivative by

    1/0.988 + 25/0.988² + 2/89
    + (5300+91×240)/(4×89³) + 3×91×5300×5/(4×89⁵) < 27.

The [annular estimate](Emission.md#finite-source-bound-and-si-budget) applies throughout this box with 4 replaced by 4.012, upper square difference 5300 and timing error from |s| ≤ 0.0001. The log and radial inverse terms average exactly. The residual including midpoint rounding is below 0.0023. The Gaussian RMS of x is w/2. Hence the total phase contribution to field norm error against exact arithmetic phases is at most

    2.1 × 4π/(3×16.62233878) × (27×0.0015 + 1.1×0.016 + 0.0023) < 0.033.

The nominal Gaussian tail norm at a stop of radius R is exp(−R²/w(z)²), with w(z)² = w²[1+(zλ/(πw²))²]. Both tails together cost less than 0.000001. Retain clipped light in orthogonal loss ports. Each stop is then a unitary routing of inside and outside light. Comparing it to leaving the nominal beam uncut costs √2 times the tail, still below 0.000001 in total. This gives a joint field error below **0.034** including projection onto the matched mode and all discarded modes. The reference beam goes to the matched mode exactly.

For n within 0.1 of an integer the ideal wrong-port norm is at most (2π/3) 0.1 √(2/3). Thus the normalized energy difference at each child misses the requested sign by at most

    lost energy + 2 wrong energy ≤ 0.034² + 2[0.034 + (2π/3) 0.1 √(2/3)]² < 0.087.

The [FFT check](../results/aperture_check.txt) compares grids of 32 to 256 points per side with a Gaussian projection computed by quadrature. Shrinking the receiver radius to 1.5 mm leaves only about 15% in both positive outputs combined at zero controls. The [packet calculation](../results/impulse.txt) integrates arrival time and Gaussian position independently, before stops. The estimates above cover stop loss. Neither calculation proves the phase screen from the three-dimensional Maxwell equation.

## From force to a pulse of restored light

Measure time in τ = ωₘt. Use a critical oscillator of spring constant K, amplitude linewidth γ and displacement unit X₀ = Lγ/Ω for optical angular frequency Ω. Normalize each logical link by the energy

    W = e c K X₀/(2√3 ωₘ).

Here e is Euler's number. The signal v is the difference of powers in units of Wωₘ. Reflection gives 2P/c on a mirror. The normalized displacement at lag d ≥ 0 from a unit signed impulse is H(d)/√3, where H(d) = d exp(1−d). This follows from the Green function d exp(−d) of x″+2x′+x. Its peak occurs at d = 1. Sending a pulse much shorter than one mechanical period is useful precisely because displacement retains its impulse.

A signal is valid when its signed integral lies within 0.12 of the requested ±1, its absolute integral is at most 1.001 and its support has width at most 0.1. Require each force center to precede the receiving read center by 1 ± 0.01, after propagation. A constant positive bias pulse has integral one. Send the bias minus two input signals to coordinate x, direct the full readout to y and split the y output equally. Each read uses 2W, so the internal link is twice a logical link. Reference phases and arrival centers are supplied by a fixed clock. No signal selects the clock.

### Physical source of the differential pulse

Use the [paired cavity design](Resonator.md), with optical decay g = γ/ωₘ = 2000. Each read has real envelope s = √(2/h) sin(πτ/h) on [0,h], h = 0.1, zero outside. Divide 2W between opposite cavities and their own matched references in fractions (1±ε)/4 each, |ε| ≤ 0.0001. With the second field conjugated and its measured sign reversed, each oriented field obeys

    aᵢ′ = g[s−(1−ifᵢ)aᵢ],    fᵢ = x + δᵢ,    rᵢ = 2aᵢ−s.

Allow independent |δᵢ| ≤ 0.005 and |δᵢ′| ≤ 0.05. Mixing each reflection with ±is gives differential power 2s Im aᵢ. Average with weights (1±ε)/2 to obtain v. Even during ringdown, v is zero when the references vanish together. Total outgoing power need not vanish. Light must leave through balanced opposing force paths without feedback. The optical equation implies

    |rᵢ|² + (2/g) d|aᵢ|²/dτ = s².

Thus ∫|v| ≤ 1 for empty initial cavities by Cauchy–Schwarz. The mechanical self-force in units K X₀ is

    B[(1+ε)|a₁|²−(1−ε)|a₂|²],   B = e c/(2√3 γL) = 37.4408.

This uses stored energy divided by length, with opposite pulls. See [Aspelmeyer, Kippenberg and Marquardt, Eqs. 4–5 and Sec. III A](https://arxiv.org/abs/1303.0733). The model neglects moving-boundary work, absorption and other mechanical modes. The self-force need not cancel.

### Why independent frequency errors are tolerable in this model

For zero incident cavity state write a as the expectation over a unit exponential lag p of

    s(τ−p/g) exp(i g ∫[τ−p/g,τ] f).

For |a|² use two independent lags p,q and take the real part. In the two cavities the phase differences inside the cosines differ by at most 0.01 |p−q|. This bound cancels the common motion x exactly. The product of shifted envelopes integrates to at most one and E|p−q| = 1. The absolute integrated self-force is therefore at most I = B(0.01+2|ε|) < 0.382. Replacing the cosine by its maximum would miss this cancellation.

The displacement is most important during illumination. Use 2sₚs_q ≤ sₚ²+s_q² and bound the mechanical Green function by the positive part of its lag. Each positive optical lag delays the drive, decreasing this bound. Weight the observation by s² and integrate. If T,T′ are independent with density s² and C is its cumulative distribution, the weighted absolute self-displacement is bounded by

    I E[(T−T′)₊] = I ∫ C(1−C) = I h[1/6−5/(8π²)].

Here C(t) = t/h−sin(2πt/h)/(2π) on the pulse. The small average displacement matters even when the impulse itself is sizable.

### A finite-response bound without assuming instantaneous reflection

On [0.89,1.11], |1−H| < 0.007 and |H′| < 0.124. Allow 0.0001 in position and derivative for old cycles. The speed of each detuning during readout is at most 3.01 × 0.124/√3 + I + 0.0501 < 0.65 since the derivative of the unnormalized mechanical kernel has magnitude at most one.

Extend f constantly beyond the pulse. In the integrated differential response write twice the product of s and its lagged copy as the sum of their squares minus the squared difference. Replace the phase integral by p times the detuning at the corresponding endpoint for each square. The phase error for either is bounded by Vp²/(2g), V = 0.65. The squared difference integrates to at most (pπ/(gh))². Averaging p² gives two. Since E sin(pf) = f/(1+f²), the result is

    |∫2s Im a − ∫s² R(f)| ≤ 2V/g + 2[π/(gh)]²,     R(f)=2f/(1+f²).

Use |R′| ≤ 2 and the weighted self-displacement bound. Including both errors costs less than 0.0092 per stage. This is an integrated bound. It does not assume an output pulse of prescribed shape.

### Close the two stages and reuse the hardware

The magnitude of the nominal signed bias sum is m = 1 or 3. Ignoring only the self-displacement already charged above, enclose |f| by

    (m ± [0.24+3.01×0.007])/√3 ± 0.0051 .

These intervals lie on opposite sides of one. Bound R by its endpoints. Widen the resulting interval by 0.0092 for the first stage and 0.00701 for internal timing, multiply by 2/√3 and widen by 0.0051. At the second stage use the smaller endpoint response and subtract 0.0092. The [rational check](../experiments/resonance/impulse.py) gives correct signed integrals above 0.967 for m = 1 and 0.988 for m = 3. The absolute integral is below 1.001. The output is a valid input for any finite, synchronized, acyclic circuit with fan-out at most two under these bounds.

A simple link loss is affordable if it attenuates every force spot by the same energy factor and preserves timing. For the probe, transmission 0.97 gives at least 0.97 × 0.913 > 0.88 in the intended sign. For the powered outputs, 0.92 × 0.967 > 0.88. These allowances apply once per external link. Internal links and references are treated as calibrated. Differential losses during ringdown could generate a force outside the pulse and are excluded.

Start empty and reuse each physical stage every 24 time units with the same port orientations. This does not require resetting its state to zero. With at most √20 drive the cavity amplitude stays below √20 and decays by exp(−g×23.9) between reads. This changes the response and self-impulse estimates by less than 10⁻⁶. The uncorrected absolute force integral of the two cavities is below 76 per read by the unit L² bound on convolution, even without cancellation. Add incoming forces to stay below 80. Beyond one time unit after the read, the self-force tail is exponentially small. The old position and velocity at the next read are bounded by summing 80 d exp(−d) at d = 22+24j, j ≥ 0, with the negligible tails added. The sum is below 0.00001. The clock must align propagation delays and avoid any unintended pulses. The proof concerns the model's periodic operation, with a new supply of energy at every use.

## A direct gravitational disturbance

A mechanical receiver near the emitter also feels gravity. To estimate the size, first remove its spring. Consider the local fractional change of proper separation of initially resting neighbors at transverse distance b = 1 m and Z = 10 m. In the linearized metric, take the derivative of the free displacement along each transverse separation and add half the metric perturbation in that direction. This is the infinitesimal separation limit. A real cavity of length L needs a finite transit calculation.

Use a = D_source−Z, w = T+D_source−s, p the transverse vector from the source cell to the receiver, d = |p|, R² = a²+d², U = w²−R² and A = 4GE/c⁴. After the emission front and before absorption the transverse free displacement divided by A is

    −(w−R) p/d² + p U/(4R³).

The proper strain adds −A/(2R) on each axis. For a circular source the leading averaged displacement is −A(T+Z−s) times the radial unit vector divided by b. Its radial derivative is positive and its tangential derivative is negative. At T = 14 m, one control and a 4 cm ring, [angular integration](../results/impulse.txt) gives +2.88588 and −2.88548 in units of X₀/L. The permitted drift is 0.005. A radial instrument with this free response would be far outside the assumed regime.

Even a critical spring acting on this local tidal coordinate has little time to help. Write the free response as u. The solution driven by u″ is u plus its convolution with (τ−2) exp(−τ) for positive τ. From first arrival to T = 14 less than 0.026 mechanical time units elapse. The radial free strain divided by A exceeds 23 per metre at T = 14. Indeed (T+Z−s)/b² gives the leading term and differentiating p/(R+a)+pU/(4R³) and adding the metric term costs less than 0.05 per metre. Throughout the front and after it the absolute radial response is below 29 per metre. Use d ≥ 0.95, 0 ≤ w−R < 24.1, and the operator norm 1/d² for the derivative of p/d². The displacement vanishes on the front, so its derivative has no delta term there. The critical response therefore still exceeds 2.5 detuning units at that instant. This signals a problem at the arrival of the intended impulse. It does not predict motion at the much later pump after the absorption fields reach the receiver.

**A cancellation to test.** Average the two perpendicular proper strains. The divergence of p/d² vanishes off axis. The derivative of R contributes 1/R to the trace and cancels both metric terms together. The mean strain per A is just

    (U−d²)/(4R³) − 3 d² U/(8R⁵).

The numerical mean is 0.000202 detuning units at T = 14. A common mechanical mode sensitive to this mean could reject the leading tidal disturbance. This arithmetic average does not establish such a mode, the behavior at later times or isolation of the optical paths. The source and probe stresses must eventually be evolved with the supports. The probe energy is about 2 × 10⁻⁴² of one active control and its length 2GW_probe/c⁴ is about 9 × 10⁻⁵⁰ m. That comparison alone cannot bound the gravitational effect of the source.

## Reproduction, energy and practical tests

The [numerical experiment](../experiments/resonance/impulse.py) uses every combination of eight parent counts and the two independent companion signs. A full-waveform integral gives both mechanical initial conditions at the pump. The two driven cavity fields evolve separately. The rail waveforms then drive four grandchildren with positive companions. For 0.005 common laser shift, 0.0001 power imbalance and center lag 0.99, the largest errors at 2048 cells are 0.000813 and 0.000155 or less. Doubling 1024 cells changes the results by less than 9 × 10⁻⁹. A [separate adaptive complex solver](../tests/test_impulse.py) checks a stage. These are single-use numerical tests. The estimates above address repeated use. A lag of 0.2, a 0.5 detuning shift or an arrival 6 m late each breaks the output margin.

| Assumption or cost | Value |
|---|---:|
| Cavity length, wavelength, amplitude halfwidth | 1 cm, 1064 nm, 100 MHz |
| Mechanical frequency, stiffness, mass | 50 kHz, 1 N/m, 10.13 ng |
| Detuning unit, allowed offset | 3.549 nm, 17.75 pm |
| Input energy W, probe energy 2W | 2.658 µJ, 5.315 µJ |
| Pump duration, peak per stage including references | 318 ns, 33.4 W |
| Two reads plus one bias per gate | 13.29 µJ |
| Two children and four grandchildren | 79.73 µJ plus probe and six companion inputs |
| Lag and repetition interval | 3.18 µs per link, 76.4 µs per word |
| Ideal optical input per gate at 13.1 kHz | 0.174 W, excluding inputs and cooling |
| Thermal RMS in detuning units at 300 K, 4 K, 0.1 K | 0.0181, 0.00209, 0.000331 |

Equipartition is an RMS scale, not a uniform noise guarantee. The 100 ps probe peaks near 106 kW. Its energy corresponds to about 2.85 × 10¹³ photons at 1064 nm. The ideal counting noise scale is about 2 × 10⁻⁷ of the probe, excluding the amplified effect of cavity force noise. The optical mechanics must withstand heating and recoil while maintaining the drift and alignment assumptions. At fixed K the probe must be refocused from millimetres onto effective masses near 10 ng. Loss, available mirror area, quantum backaction, seismic displacement spectra and the stability of the common mode remain unverified. No closed energy budget for generating the two axial controls is available.

**Small analog.** A critically damped impulse response can be checked with two buffered RC sections in series. Use 10 kΩ and 10 nF per section for a 100 µs time unit. Use a synchronized generator to apply a 1 V, 10 µs rectangular pulse centered at time zero, then sample the second buffer at 100 µs. Expect about 36.8 mV, since the convolution kernel is d exp(−d). At 20 µs expect about 16.3 mV. Measure both time constants, use 0.1% matched ratios and a 10 MHz or faster buffer. Record a dark trace and the residual before a second pulse 2.4 ms later. With a scope at 2 MS/s or faster, average repeated traces to below 0.1 mV RMS and reject the model if the measured peak differs by over 1% after gain and time calibration. Budget USD 10–30 excluding instruments. This only tests the delay law. A further experiment needs two optical resonators, a calibrated moving reflector, an independent frequency offset on each side and simultaneous loading by both destinations.

The [Lean checks](../formal/Impulse.lean) cover finite identities. The analytic estimates, [rational constants](../results/impulse.txt), independent numerical controls and hardware proposals have different evidential status. No laboratory measurement is claimed.
