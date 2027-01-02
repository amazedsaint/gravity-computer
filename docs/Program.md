# What would establish a reusable gravitational gate?

Put a parent between two receivers. Each receiver also has an input of its own. Write the parent, let the receivers respond and test their outputs with two further loads. A successful trial requires the right five results, enough energy to write them, a physical record of the inputs and an unobstructed path for the next signal. Repeat across all 16 settings of the four independent inputs.

The [moving balances](Yaw.md) get through the five writes in a powered model. Establishing the force in a real instrument is the immediate experimental question. The [radiation models](Detuning.md) test what a finite gravitational pump would have to supply. They have yet to deliver the full set of signals to two independently loaded gates. This page follows the dependencies from each claim to a test that could invalidate it.

The [installed SDK](../SDK.md) exposes independent checks of reversible bookkeeping, optical readout and wave reception. Its command line reports a failed signal test as data. Inspect the measured quantities as well as the exit status.

## Experiments that can change the conclusion

| Decision | Observable | What would count against the design? |
|---|---|---|
| Is the coupling gravitational? | At a neutral receiver, reverse both mass contrasts and the source position. Measure the part odd in all three. The eight-tip prediction is −72.07 pN m at 25 cm and −12.04 pN m at 30 cm. | A sham exchange reproduces it, or correlated errors consume the 0.721 pN m allowance at 25 cm. |
| Does the gain survive loading? | After the pair test, load both children, vary their operands independently and measure the field at two further loads. Hold a separate powered record through 59 hours. | A child leaves the 0.001 rad source tolerance or the readout, hold and force budgets fail. |
| Does a wave pump make two usable copies? | For a unit symbol difference, project both output fields onto specified orthogonal modes. Check both input phases and count the flux in every other channel. | At 4% error the required norm is at least 1.357645. A linear positive-action isometry has norm gain one. |
| Does the elastic support preserve the signal? | Compare timed equal outward end impulses at different lengths, measuring both tips and the center. | A reversed sign at the required read time or residual ringing that changes the next result defeats the proposed receiver. |

The [carry](Carry.md), [wave](Action.md) and [optical](Bar.md) tests use different observables. A passing result in one cannot supply a missing physical component in another.

## What depends on what?

~~~text
Hybrid path
Qualify clamps under load → measure spindle tilt and swing → calibrate optical pickup
Reverse fixed loads → bound support gravity → measure guide reactions
Two balances → measure gravity and bound stray torque → local powered write
       → load two children → reproduce the field at both outputs
       → test retention, finite timing errors and routing under full load

Radiative path
Localized parent emission ──> amplitude and wavefront at a flat exit
                                      │
Vacuum geometry ──> carrier match ────┼──> packet and pump overlap
                                      │            │
Pumps and history ──> action ledger ──┘            v
                                         all eight terminal fields
Aperture → fit pilots → causal timing ───────────> timed readings
                                                   │
Causal access and collapse checks ────────────────> two live children
                                                   │
Error bounds and resource scaling ────────────────> circuits and hardware
~~~

## Can we identify the force before we build the line?

An actuator, a support or a patch of charge can transmit the data through a channel the design never intended. Start with the noise and motion of one station. Next ask whether changing the source masses produces the gravitational torque at a second station. Only then does it make sense to load both children.

| Test | Evidence and scope | Missing measurement or derivation |
|---|---|---|
| Shared frame | [Differential suspension](Yaw.md) removes common acceleration in the matched model. Rational margin for independent fixed rate errors up to 0.01% | Measure complex response, thermal noise and residual gravity of the supports under yaw injection |
| Optical readout | [Finite detectors](Readout.md) give a conditional signed voltage above 12.62. Simulated writes pass with both spots tracked | Sweep common tilt with a calibrated difference. Reject a sign flip, delayed recovery or drift above 128 pA referred to the input |
| Optical exchange | [Four exposures](BeamSwap.md) give signed voltage above 12.25 under matched routing and within-pair stability | Switch the beams with calibrated mirrors. Measure 5 nm path repeatability, 64 pA pedestal rejection, charge injection and early clipping |
| Simultaneous currents | [Cross multiplication](CrossRead.md) gives signed hold input above 11.355 under the stated guards. The deterministic model passes 80 writes | Calibrate four current channels. Test 600 ppm drift and measure product offsets below 5.12 µV at the chosen scale |
| Finite exposure timing | [Paired currents](Sampling.md) give a conditional signed latch above 10.066 | Inject synchronized 100 Hz ripple and 100 µs skew. Check equal mirrors and sweep the phase before trusting the clock |
| Arbitrary illumination changes | [Shutter overlap](Shutter.md) gives 8.163199 ppm for 0.8 µs skew. Ideal counting gives a conditional final level above 10.0167 | Measure time kernels, velocity, timing gaps, noise bandwidth and covariance. Test the −11.285577 sign reversal |
| Loaded read windows | [Mechanical rates and counting](Speed.md) give a conditional latch above 10.41539. In 80 simulated writes, 0 fail at nominal skew, 36 without gravity and 28 at 100 µs skew | Resolve 9.723 nm of pointing per spot, check detector covariance and test the loaded suspension under injected yaw |
| Repeated additions | [One moving frame](Line.md), 424 of 424 simulated writes, 156 misses with gravity removed. Analytic bounds for at least four digits under rigid and thermal assumptions | Test local bending under loaded yaw, measure the gravity of the frame and repeat the hidden-mass controls through reloading |
| Independently turning mounts | [Spring-coupled fork](Mounts.md) passes 80 simulated writes. Soft mounts can pass all signs while missing all 80 levels | Measure complex leakage, tilt and pin motion on loaded dummy stations. Repeat under blinded mass reversals |
| Static installation | [Weight and alignment](Leveling.md) leave 3.9725 pN m at 2 µm, 3 µrad and 1 mg. At 60 µrad, balancing the tips changes 36 misses to zero. For a common rail tilt, a fixed spring adjustment leaves 1.2765 pN m | Reverse trim and tilt independently. Measure drift after settling, guide friction, cross-axis acceleration and wire creep |
| Hanging wheel | [Two transverse modes](Suspension.md) lie near 0.551 and 1.441 Hz. The linear model bounds the dipole torque during a settled smooth write below 0.030 pN m. A 1 nm support drive can move the hub by 86.13 nm | Qualify fiber and clamps under load. Measure the optical response to swing, then include unbalanced loads and a measured actuator response |
| Moving spot | [Coupled seven-wheel simulation](Moving.md) with balanced rotors, thermal motion and photon counts passes 80 writes near normal incidence. An elevated ray passes at 0.004°. With intersite gravity off, 36 fail. At 45° a shake alone costs 72 voltage margins | Independently move a mirror without yaw. Test beam clearance, added mirror mass, drift and mechanical reaction. Repeat with measured guides, unbalanced rotors and both loads |
| Mass beside the wheel | [Loaded sight](Head.md) gives a conditional bound below 3.30 pN m for direct additional torque. Balanced weights pass 80 sampled writes. One-sided weights cost 28 or 36 | Reverse the local imbalance at ±0.2 and look for −34.032 pN m half-difference. Measure moving support forces, trim, gravity of arms, bond strength and clearance |
| Thermal motion | [Continuous-time bound and 30-state trajectories](Thermal.md) with a free equilibrium initialization and specified deterministic errors | Measure differential noise, controller transfer and response to yaw before adding a gravitating source |
| Attribution | [Charge counterexample and hidden mass exchange](Controls.md) | Bound swap-correlated torque with blind runs, sham exchanges and independent displacement, charge and tilt measurements |
| Balanced wheel | [Torque certificate, hold induction and coupled half-adder](Balanced.md) | Measure the triple reversal at zero receiver angle, then test release and powered loading with the shells surveyed |
| Gravitational links | [Powered torsion line](Torsion.md), analytic bounds, 80 simulated writes and a continuous register exchange | Isolate a two-site signal, measure the loaded response, then test two children and downstream loads |
| Carry and memory | [Live ripple and recoverable operands](Carry.md) with numerical controls and discrete Lean proofs | Test the gravitating pair under a 59-hour powered hold and both loads, measure clearing and support reaction |
| Routing | [General register compiler](../results/torsion.txt), Boolean replay on 185 sites with fixed zero carry in | Measure analog drift and parasitic torque over the program duration, quantify history and reset |

### Which result would fail first?

A seven-wheel fork on a yaw spring loses ten writes when sensed against its base. With spherical references, [independent equations](../results/yaw.txt) pass all 80 writes. A continuous latch and a sampled calculation have different write angles without subtraction. Measure the two transfer functions during base excitation and test loaded operation with independent noise records.

Independent covariance calculations and a [rational crossing bound](../results/thermal_bounds.txt) separate the physical wheel excursion from the readout error. A shared noise path passes [three refinements](../results/thermal.txt). The thermal initialization and active damping assumptions need bench tests before extrapolating to a run of many words.

Alternating electric charges can pass the full line test even with gravitational coupling removed. Exchange hidden masses with the same clock and outer surfaces. A [synthetic correlated force](../results/controls.txt) defeats this statistic too. Calibrate charge and load dependence, then repeat at changed pitch before assigning a gravitational origin.

The tests use different mechanical systems. In the two-ended model, changing damping can spoil a write. In the eight-tip model, matching the exterior shape suppresses some spurious effects but leaves forces from changing internal masses. The adder keeps a carry over many hours. Each of those assumptions needs its own control.

The [damped oscillator envelope](Torsion.md#how-closely-must-the-damping-be-tuned) protects the operating interval for fixed ratios within 4% of critical damping at 34 units per phase. Excess damping can preserve the wrong bit. Measure step responses under load, check for delayed support motion and test leakage over a three-phase hold. The [stress tests](../results/damping.txt) do not bound unmodeled dynamics.

Alternating hidden cores on two squares preserve the inertia tensor. Both loaded outputs for sum and carry work in a [nine-rotor mechanical model](../results/balanced.txt). Equal tip masses can still torque a receiver during motion. Run a settled triple reversal with blinded source and receiver contrasts and an independent tilt and charge budget. Compare against a support model before extending the powered circuit.

[Four-digit trajectories](../results/carry.csv) pass all 512 input words with electrically powered retention. Independent review matched all 144 row entries to Lean and checked the final-unit voltage bound. Cutting the first carry interaction throughout would also disturb its formation. The [delayed cut](../results/carry.txt) preserves all first-digit writes. Test the real front end with sham exchanges and loaded endpoints before building a line.

The [two-word replay](../results/line.txt) includes the reactions, thermal motion and timed reads of 35 loaded stations. Independent derivations checked the yaw tails, force sums and variance bounds. For the next mechanical test, vary the load distribution at fixed inertia. A differential response above the allowance invalidates the one-mode support model even if the sums agree.

## What must escape from a gravitational collision?

A pulse can focus so strongly that a putative receiver never gets the result. Even without trapping, a detector can report the correct sign while the outgoing field is too weak to drive a second collision. Compare the mixed signal with a specified child input before attempting to route it.

| Test | Evidence and scope | Missing measurement or derivation |
|---|---|---|
| NAND and history | [Scheduled spectral circuit](RelayTest.md), [reversible model](Pump.md) | Measure the radiation record and account for each supplied path |
| Collapse | [Localized tests](PairVerdict.md), limited readout | Evolve the actual finite source, check constraints and accessible exits |
| Local source | [Exact mixed residual and polarization](Resonance.md) | Repeated labels and a controlled remainder in a common tensor norm |
| Single terminal | [Tilted recurring high carrier](Reversal.md), analytic and interval results | Supply the other momenta, maintain phase and derive net gain |
| Aperture | Alternating trace certified, inherited parallel rays cross | Propagate diffracting fields through the crossing, retain both helicities |
| Changing pump axes | [Positive-action obstruction](Action.md) for linear intertwiners | Derive and measure conjugate mixing on a complete localized scattering solution |

### Matching a ray and paying for a field

In the aligned geometry, conservation of a null momentum component rules out direct reuse. A tilted region can match a single high-frequency input. Reversing the axis gives two candidate arrivals, but a past-inextendible timelike curve can miss the proposed parent side and a fixed clock rejects sufficiently long packets. The [ray and wave analysis](Reversal.md) keeps those causal and timing conditions separate.

Alternating the transverse focusing direction bounds a sequence of rays but forces an initially parallel beam through a focus. A complex Gaussian solution and a Fourier evolution agree through eight cells for each separated transverse factor. Its norm remains constant. This motivates the action test.

A fixed-pump sequence preserving positive wave action cannot feed two disjoint modes at 96% of input difference. [Symplectic examples](../results/action.txt) attain the required conjugate amplitudes abstractly. The analytic proof requires complete matching surfaces, excludes zero null momentum and does not apply to finite-amplitude nonlinear logic. Test both input phases and all scattered flux with a localized pump.

## Can a finite pump supply the missing gain?

| Test | Evidence and scope | Missing measurement or derivation |
|---|---|---|
| Two destinations | [Two finite-packet responses](FinitePackets.md) at seventh order | Finite-delay error and nonlinear evolution, including the energy ledger |
| Pump energy | [Sharp radius exponent and two-output budget](EnergyBounds.md) for a single internal pole at any delay | Additional internal cones, nonlinear remainder and depletion |
| Same-frequency path | [Cubic source and two receivers](Cubic.md), fifth-order response and [uniform radius bound](CubicBound.md) | Certified integration, different input modes, backreaction and net energy |
| Forward scattering | [Finite boxes, angular bound and phase kernel](Forward.md) | Repeated labels, feedback of the probe stress and treatment of zero transfer |
| Resonant exchange | [Sharp local polarization bound](Exchange.md) and certified amplitude interval for a conditional three-quartet Hamiltonian | Include diagonal phases and finite packets, establish a logical code, drive actual child regions |
| Diagonal shifts | [Energy exclusion and fixed offsets](Detuning.md) for a specified diagonal Hamiltonian | Derive both projected shifts and overlap profiles from finite waves in the same geometry |
| Rotated children | [Exact central directions and spin](Handoff.md) for three cells. A second layout avoids extra triples for 31 cells | Compute which packets overlap in a finite pump region |
| Finite receiving disks | [Linearized packet projection](PacketLink.md) puts both magnitudes inside [0.649, 0.711] for specified spectra and an action budget | Derive emission and the child's nonlinear coupling kernel. Bound the difference from the prescribed packet and coherent observation |
| Local selection | [Cubic transport](Shape.md) gives a line integral. Fixed turns exclude nonzero repeated shapes. Alternating rolls bound widths, while two selections retain at most 0.789910 of the norm before coupling | Check leakage and diffraction with the generated field. Evolve both loads, forward terms and pump depletion at finite energy |
| Two coupled loads | [Sixteen traveling fields](Budget.md) give a per-terminal ceiling of 252/650183 under a slice norm condition. The integration tests two links and four outputs | Include finite metric stress, diffraction, omitted channels and the second logical level in a common geometry |
| Diffracting waves | [Causal cubic network](Diffraction.md) gives 7/17 and 14/51 difference ceilings. A periodic simulation tests both signs | Derive a uniform estimate for the derivative interactions and changing geometry |
| Cubic radiation | The selected on-shell vacuum term gives less than 2.526 × 10⁻³⁶ in the narrow 900 Hz example | Check which other bands can reach a receiving mode and whether phase can be restored |
| Both interactions | [Full signed fifth-order response](Crossings.md) at fixed angles, coefficient 0.369234493875 for radius 0.001. Integer bounds and analytic time ordering | Control the nonlinear remainder and forward channels. Verify causal access with finite sources |
| Overlapping pump | [Cubic interference](Transfer.md) in total energy costs at most 80 times squared fractional radius times normalized pump energy. Two separated patches have a different amplitude limit | With both inputs varying the [difference bound](Transfer.md#could-a-weak-signal-steer-a-stronger-probe) costs a factor 2/√3. Test illuminated receivers with backreaction and a phase reference |
| Illuminated outputs | [Translated pump](Bright.md) cancels the forward singularity. The smaller change is below 1.248 × 10⁻²⁸ of the pump difference in the specified 900 Hz example | Include other channels, model a finite reference and derive how a parent physically displaces the pump |
| Frequency readout | [Full-record flux](Passband.md) has a uniform bound for spectral masks of bounded variation. A coherent projection at a fixed origin can retain the forward phase | Transport a physical reference and finite detector in the same metric, then check the term with the clock included |
| Timed exposure | [Four pilot patches](Arrival.md) remove the affine delay at first order. The translated pump example gives less than 3.661 × 10⁻²⁹ of incident probe energy in differential response | Derive finite array baselines, latency, synchronization and jitter. Test unequal pump moments and angularly varying trigger slopes |
| Physical aperture | [Scalar plane collector](Collector.md) needs radius above 883,338.61 km to collect half the squared norm of one pilot in the specified cone. Rational bounds enclose the disk threshold | Transport a finite reference, measure mixed pilot fields, include latency and test whether a much smaller sampled fraction suffices |
| Directional timing | [Four known pilots](Array.md) at s=0.15 admit a calibrated fit with error gain ≤136.86854445 in the scalar field norm. Arbitrary unknown patches cannot be rejected exactly by a bounded linear reading | Derive a causal estimator with a physical array, target overlap and detector noise. Test unknown phase and the regular scattering term |

### Bandwidth and competing interactions

Exact componentwise matching by a fixed nonzero sum of plane pumps excludes a nonzero square-integrable incident spectrum, even with temporal bandwidth. A finite-window source trades fidelity for buildup. A distribution of pump frequencies allows the total momentum shift to vary.

Choose a crossing with equal output and low frequencies. Using identical high pairs creates a spurious zero-frequency intermediate. A null rotation removes it while preserving the shared carrier. Two signed outgoing terms receive radiation from the same parent. Their amplitudes decay as inverse distance. The free four-input child channel cannot restore the signal at the tested pump normalization.

Pair crossing waves to estimate the whole signed term in a free-energy norm. A retarded time integral controls the pole even at finite delay. Arbitrary pulse shaping cannot improve the seventh power of bandwidth. A compact family reaches that power with both receivers many widths away. The [integer enclosure](../results/energy.txt) bounds constants. The [Lean audit](../formal/EnergyBounds.lean) covers finite identities and the [numerical comparison](../results/delay.txt) tests limiting phases and detuned tensor composition.

The [first extra cone](../results/cones.txt) enters between radii 0.0120 and 0.0123, with a positive-frequency final output. The competing subtotals overlap, so they cannot both be propagators in one tree. The three-input residue followed by the five-input continuation gives nonzero components in both polarizations at the constructed states. Test whether the needed fresh wave and two parent waves overlap at finite delay. Include competing signed counts and check interference. Competing priorities are finite-radius phase errors, depletion and repeated-label interactions.

Joint translation of the fresh pumps suppresses the competing triple faster than any power at fixed smooth profiles. Place all three waves at the source instead. Two rotated cubic receivers accept the conjugate field and restore the carrier frequency. Exact contractions, a retarded limit, a uniform fourth-power bound and a [finite-width shell test](../results/cubic_packets.txt) support the selected responses. [Electronic phase mixing](Mixer.md) illustrates a 4% contamination hidden by a correct phase slope.

At one width of delay the [principal value and regular terms](../results/retarded.txt) distinguish strong forward response from residual overlap in reverse. Closing the scattering angle on the width scale avoids a power loss. The same near-forward kernel appears at first order in a gravitational phase calculation. The [Ricci identity](../results/spin_pp.txt) is a symbolic check for linear test waves on a dust spacetime. The [readout bounds](../results/forward.txt) combine a passive mode transform with continuous propagation estimates. The [periodic experiments](../results/paths.txt) and finite-delay averages are numerical observations.

### What survives when the pumps deplete?

The two intended momentum matches force an exchange channel. The [exact polarization calculation](../results/exchange.txt) gives a positive lower bound on the maximum response over incident polarizations. A selected state can still be dark. The [integer enclosure](../results/exchange_bounds.txt) uses the product of three incident scales divided by the receiving scale, with an independent bound from shared action on the first arm. It controls one amplitude band. It leaves phase errors undamped.

A [Hamiltonian inequality](Detuning.md) rules out simultaneous arrival for a class of uncorrected self shifts. The [fixed correction](../results/detuning_bounds.txt) permits nonzero residual errors at unit strength. Independent rotating coordinates and fixed-step equations reproduce the trajectories. Equal integrated overlaps with different timing can fail. Compute the diagonal and off-diagonal interactions of the same finite packet before treating the offsets as available controls.

Even perfect alignment leaves a spatial problem. In the three-cell example the chosen spectral cap and 0.99 collection specification require a disk radius above 131,000 km at 900 Hz. [Count the competing directions](../results/handoff.txt) before assigning an aperture. A useful alternative is to separate interactions in time and compute which packets actually meet. This can relax the need to exclude every momentum match everywhere.

The [window calculation](../results/packet_link.txt) uses a 3.79 million km radius. This is a specific example above the necessary minimum. Phase coherence fails over a long enough flight even though the central ray still hits the detector. Gaussian pumps weight the signal along a line in a separate weak model. The two loaded models track straight transport and flat diffraction with frozen couplings. We still need a common metric with diffraction, full scattering and the energy of the finite pumps.

## What if a receiver uses light and local power?

Light can read a gravitational disturbance. For a gravitational computer the reading must ultimately control a source that other gates can feel. Track momentum through emission and absorption and compare the resulting motion with the intended optical force at the time of the read.

| Test | Evidence and scope | Missing measurement or derivation |
|---|---|---|
| Finite emitter | [Conserved symmetric decay, falling mirrors and two optical powers](Emission.md) in linearized gravity | Matched finite modes, control regeneration, probe stress and nonlinear error |
| Absorber recoil | [Retarded transverse mean](Recoil.md) in linearized gravity | Include extended mirrors, clock response and elastic transit |
| Finite receiver | [Free radar length and optimal angular sampling](Radar.md) | Resolve partial wavefronts and bound nonlinear and elastic transfer before combining actual optical signals |
| Source shaping | [Twelve copies suppress the error at each free arm](Bundle.md) with ideal folded rays | Bound source-generation errors, include measured elastic support dynamics, test optical collection and nonlinear corrections |
| Elastic receiver | [Retarded bar response](Bar.md) and optical sign reversal | Measure damped, finite-area, finite-end-mass transfer during repeated excitation |
| Phase readout | [Two three-path probe sets](PhaseReadout.md) with prescribed matter | Generation of the parallel background and reuse of both true modes |
| Finite optical packet | [Scalar screen, aperture stops, arrival delay and two force outputs](Impulse.md) | Derive wave transport and reflection from geometry and finite elastic hardware |

### Where unwanted motion enters

The [finite source](Emission.md) balances emission and absorption momentum. Direct free clocks lose the logarithm. Folded rays give two optical readings with opposite relative phases for the two true counts. The clock and mirror calculation is analytic at first order. [Lean](../formal/Emission.lean) checks algebra, [rational bounds](../experiments/resonance/emission.py) cover the phase margin, and [direct metric integration](../results/clock_check.txt) is a numerical cross-check. The electrical coupler is an unbuilt analog.

Retaining both recoiling absorbers gives a positive delayed transverse drive in the thin-ring model. Evaluate disturbance at readout, including the response of the receiver. The nearby test fails its tolerance. A smaller local response at larger distance still needs an extended detector calculation.

Include the free arm, clock and returning light for a finite hollow source. The fourth angular harmonic survives an orthogonal pair. A [minimax calculation](Radar.md) gives an exact worst kick for positive weighted combinations. The two-control case requires eight directions in the stated class. A weight error defeats a seven-arm nominal example. Next bound local fields and large individual mirror motion before cancellation and derive a supported detector with a measured transfer function.

Share the emitted energy among twelve copies. This [protects individual free arms](Bundle.md) under antipodal symmetry and a bound on angular weight error, and retains the ideal folded phases after retuning. One part per million moved to a single pair fails a late read. The next decisive calculation should propagate the local tidal drive through the front crossing with a finite elastic mode and an actual optical force distribution.

The [bar experiment](../results/bar.txt) uses a separately derived Laplace solution and checks free light time and the pressure response independently. A quiet support can reverse the intended signal. Measure the actual elastic modes, then include backreaction during readout.

## Which part of the experiment can a laboratory analog test?

A material device can test amplification, timing, phase recovery and loading. The energy used by that device must appear in its budget. Even a fully successful electrical test leaves the gravitational input and output mechanisms to be demonstrated.

| Test | Evidence and scope | Missing measurement or derivation |
|---|---|---|
| Gravitational phase | [Exact parity relation and packet return bound](Parity.md) | Signal-dependent detuning, two accessible modes and a powered alternative to absorption |
| Optomechanical restoration | [Two continuous child drives and static margin](Resonator.md) in a pumped model | Measure residual force, dissipation and noise and derive a gravitational input link |
| Pulsed gate | [Two powered stages with a periodic reuse bound](Impulse.md#close-the-two-stages-and-reuse-the-hardware) | Test a common mechanical mode, loss, noise, recoil and propagation through absorption |
| Selective restoration | [Monotone delayed electrical model](Settling.md) and contraction for a shared drive | Measure reset error, extra poles, loads and power. Bound the return of gravitational error modes independently. |
| Experiment | [Voltage analog](Tabletop.md), simulated | Measure calibrated transfer, loading, power and all word transitions |

The [parity potential identities](../formal/Resonator.lean) and [radial integrations](../results/parity_scatter.txt) test a natural gravitational phase law. An analytic packet bound limits the escaping energy. The [powered alternative](../results/resonator_gate.txt) has a certified static error enclosure and a numerical six-coordinate test. The room-temperature example fails the detuning budget.

A [pulsed front end](Impulse.md) maps a short optical packet into two force patterns. The Gaussian and time integrals assume a scalar phase screen. The optomechanical interval proof is analytic with [rational constants](../experiments/resonance/impulse.py) and [Lean algebra](../formal/Impulse.lean). The [six powered gates](../results/impulse.txt) are a numerical observation. A radial receiver at one metre fails a local tidal drift test. Taking the transverse mean cancels its leading source term in the free-separation limit.

A rotating background would require a simultaneous calculation of escaping power, phase and horizon flux. A powered bench receiver instead needs two calibrated loads, a measured reset, and independent checks for actuator pickup. The decisive test for either route is what arrives at the next gate.

## Source and verification scope

The [literature map](Sources.md) distinguishes the scheduled vacuum construction, Newtonian scattering and localized readout. The [connections guide](Connections.md) covers critical dynamics and optical switching. The source comparison covers the OpenAI mathematics collection through the December 31, 2026 entry. The 20 pinned files and referenced ranges were verified. The terminal and alignment rules of Vacuum I and the return and interior geometry in Vacuum IV were checked directly. This does not independently verify the manuscripts. The wider literature review, full formal analysis of propagation, physical resource audit and end-to-end numerical relativity remain open.

The [carrier](../formal/Reversal.lean) and [radiation](../formal/Radiation.lean) proofs cover finite algebra. The [packet bounds](../results/packet_support.txt) combine interval calculations with the analytic coarea and retarded propagation arguments. The [interval bounds](../results/reversal_certificate.txt) use exact fractions. The [clock records](../results/reversal.txt) and [switching estimates](../results/tabletop.txt) are floating-point tests. The separated Gaussian solution is analytic. A finite-energy realization remains hypothetical. Future claims should include a separate derivation, controls that can fail, causal checks and an accounting of all pumps.
