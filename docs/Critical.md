# Can a subcritical pulse restore two gravitational signals?

## Experiment goal

Determine whether **one finite pump setting** can amplify the part of a vacuum collision that depends on both input signs, deliver two reusable NAND waveforms and leave the input record in separate radiation, while the spacetime stays regular. Compare at fixed launch scale, receiver frame and clock. The [uniform-grid pilot](Pilot.md) tests the solver, early focusing and child projections. The [adaptive study](Adaptive.md) tests whether the focus occurs too early. The [displaced-pump experiment](Delayed.md) tests sign and timing choices on a shared initial metric. The [jitter analysis](JitterLimit.md) gives a conditional limit on scaling, and the [reflection test](VacuumLimits.md) addresses shape tolerance. A dispersal endpoint remains open.

| Decision | Evidence required |
|---|---|
| Locate an operating range | For every input row, resolve dispersal and trapping on a locally monotone branch. Intersect dispersing ranges across perturbations, resolutions and controls, allowing ±1% pump jitter. |
| Detect useful amplification | Both child projections move toward the target q = 0.5 and the worst full error decreases against pump-off by more than justified numerical uncertainties. Verify with erased inputs and held-out settings. |
| Claim restoration | Maximum relative error ≤ 0.064 for both complete incoming child states under ±10% launch and ±1% pump errors. Evolve all 16 forks directly without decoding or replacement. |
| Claim a gravitational computer | Satisfy the above in one finite-energy, regular solution with causal isolation of history, independently distinguishable outgoing records and a closed energy balance. |
| Stop or refine | Keep failed checks, solver exits, conflicting grids, missed surfaces and unresolved endpoints separate. Retire a failing geometry or repair the solver. No bisection across missing evidence. |

A negative or unresolved experiment is useful if the data specify the tested range, controls, failed criterion and next decisive test. The [SDK](CriticalSDK.md) and [finite bounds](OperatingWindow.md) make the interval and uncertainty calculations reproducible.

## What transfers from the literature

- OpenAI's [December 30 preprint, abstract](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L134-L156) describes a singular vacuum evolution with no black hole in the maximal Cauchy development. Its [step Vi1.1](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17894-L17901) imposes zero first derivatives at logical states and a common profile on active spectral peaks. Test those two properties separately at the physical ports. The paper's zero-preserving Boolean rule and spectral encoding differ from signed NAND. The proposed experiment requires **regular dispersal** after the interaction. A singular solution without a detected horizon fails that requirement.
- [Baumgarte et al. (2023)](https://arxiv.org/abs/2305.17171) found agreement between three codes but no universal vacuum critical solution across their families. [Baumgarte, Gundlach and Hilditch (2026)](https://arxiv.org/abs/2606.27431) encode waves in extrinsic curvature and obtain approximate echoes and moving curvature maxima. This motivates using the project's transverse-traceless extrinsic-curvature data and tracking multiple foci. Neither study supplies a transferable threshold or gain exponent for these three-dimensional data.
- [Pretorius (December 2026)](https://arxiv.org/abs/2612.21206) conjectures polarization instability and repeated bifurcation from axisymmetric simulations. Track both polarizations and off-center peaks. Use axisymmetry only to validate the solver. A split curvature peak need not produce two independent traveling waves.

## 1. Qualify the solver before tuning

The [initial geometry test](StrongPump.md) gives a conservative rejection criterion for the central R pump before evolution. Use the [two-port SDK](Diagnostics.md) to compare held-out measurements with a fixed child template.

Use the files `experiments/localized/{pump.py,evolution.py,harmonic.cu}` as the weak-field baseline. Reproduce the archived unit-width R case at ε = 0.01, p = 1, t = 1.97 on 8, 12 and 16 cells per unit. Keep the measured archive separate from new simulations. Check both port tensors and the harmonic constraint ratio. The finest archived estimate of the optimal equal-level affine amplitude divided by ε is about 6.39 × 10⁻⁶. This is a diagnostic of that geometry, observable and time.

1. **Initial data.** Keep the two unit balls centered at x = ±1.5 and the central half-radius pump. Disjoint seed supports give the same conformal source for all four signs at fixed magnitudes. Recompute the constraints whenever the magnitudes or geometry change. The three-packet 32-step fixed-point iteration may fail for strong pumps. Use continuation and damped Newton steps on the Hamiltonian constraint, require positive conformal factor and verify convergence of both constraints and ADM mass on larger domains. A stalled elliptic solve is inconclusive.
2. **Evolution.** The uniform receiver runs freeze outer layers and sample two shell times per run. The adaptive diagnostic uses a central nested grid and short time series. Use a validated adaptive vacuum evolution with controlled boundaries and full time series. Benchmark flat space, a known black-hole horizon, weak pulses and an independent axisymmetric collapse family first. For example, use 2:1 refinement around *all* curvature maxima, with three base resolutions, a smaller Courant step and a farther boundary. Compare identical physical parameters across resolutions. Monitor harmonic or formulation constraints, Hamiltonian and momentum residuals, spacelike slices, proper time, and the real and imaginary parts of Weyl invariants. Refine on gradients as well as scalar curvature. Repeat candidates under a second slicing. Retain unresolved runs.
3. **Causality.** Follow null fronts from both sign-carrying supports into each focusing region. Even the flat estimate gives earliest arrival at the center at t = 0.5. A pump that concentrates and leaves before both signs can affect a focus wastes its sensitivity there. Test a delayed, initially ingoing pump in a separate constraint-solved family if needed. Control the arrival time with the same geometry for all rows.

## 2. Measure the operating margin

Scan positive p for each polarization separately, starting with the isolated pump, then all four rows. Treat pump reversal as another family. Record one of three outcomes on the initial slice and throughout each run.

| Outcome | Required evidence |
| --- | --- |
| Reject for trapping | A converged closed future trapped surface, or conservatively a marginally outer trapped surface with negative ingoing expansion. Repeat at higher angular and spatial resolution. |
| Candidate dispersal | No such surface found with repeated searches, resolved curvature that peaks and decays, outgoing radiation and a regular interior through an extended observation window. |
| Unresolved | Solver or horizon search failure, insufficient resolution or runtime, boundary contamination, nonconvergent constraints, persistent growth or conflicting diagnoses. |

Use several surface centers and radii around each focus and a common enclosing surface. [Thornburg's finder](https://arxiv.org/abs/gr-qc/0306056) assumes a star-shaped surface relative to a chosen origin. A missed surface cannot establish global absence of trapping. Lapse collapse, high curvature, and a code crash cannot establish black-hole formation.

Bracket a local transition with dispersal below and trapping above. Check intermediate samples for reentrant behavior before bisection. An unresolved midpoint cannot move either endpoint. For each row and perturbation, retain the bracket at each resolution and the shifts under gauge, domain and time step changes. Stop tuning when these shifts rival the bracket width. Evaluate all rows at **one common pump**, never at individually tuned operating points.

Let L be the lowest resolved dispersing endpoint across required rows and input perturbations, reduced by an empirical numerical uncertainty allowance. For a locally monotone branch with fractional pump-setting uncertainty ρ, require

    (1 + ρ) p_nom < L.

Even for a perfectly known common threshold p* and L = p*, a ±1% relative error in p requires a nominal fractional detuning 1 − p_nom/p* greater than 1/101, about 0.9901%. The low setting must still restore. This is a proposed engineering tolerance transferred from the mode model. The relation between its reservoir variable and p is unproved. If the response is nonmonotone, map contiguous usable intervals and test interior settings explicitly.

### A limit on one-dimensional switches

Suppose the entire signal reaching a switch is z = p + ν − k(a+b), with k positive, input signs a,b and unknown pump error ν. At ν = k the 01 word gives p + k. At ν = −k the 11 word gives the same value. If both settings are possible, a deterministic response to z cannot give opposite signs reliably, even with arbitrarily high gain. This assumes uncertainty between uses and no independent measurement of the pump. Test a separate reference channel or several distinct field components if a single effective parameter fails. The [formal checks](../formal/Coherence.lean) include this ambiguity in integer units.

## 3. Test gain, restoration and leakage separately

Freeze receiver geometry, clock, local frame, width and template on calibration runs. Test both y = ±1.5 ports independently. Use ε = 0.01, 0.005 and 0.0025, including pump-off, pump-only and one-input controls. Save the complete incoming fields over a fixed window. Check the coordinate tensor for continuity and a geometrically defined observable such as tidal readings along specified detector worldlines for physical interpretation.

**Fast rejection.** In a common norm let T be the desired template and X the four measured rows. For signs Y = (−1, −1, −1, +1), the target mixed term is εT/2. If every row satisfies ‖Xᵢ − Yᵢ εT‖ ≤ τ ε‖T‖, the triangle inequality gives

    ‖M − εT/2‖ ≤ τ ε‖T‖,     M = (X₀₀ − X₀₁ − X₁₀ + X₁₁)/4.

At τ = 0.064, each port therefore needs ‖M‖/(ε‖T‖) ≥ 0.436. A resolved upper estimate below this level rejects that encoding at that setting. Use the actual child norm when the archive normalizes by a different template. A larger norm alone can point in the wrong direction. Report the exact equal-level affine bound separately. Approximate equality of the three negative outputs relaxes its hypotheses.

**Held-out test.** Per candidate and ε, combine independent input magnitudes {0.9, 1, 1.1} ε with pump settings {0.99, 1, 1.01} p_nom. This costs 108 evolutions per resolution before controls. First screen the four clean rows. Add interior random draws, timing, polarization and shape errors to any survivors. Measure worst full-waveform error, pairwise history gaps, delays, and finite-difference response to each perturbation at each logical state. Check for shrinking errors as perturbations decrease. Report convergence of M itself, since subtraction can amplify truncation errors. An empirical grid pass covers only the sampled settings.

**History and reuse.** Extract Bondi news by [Cauchy-characteristic extraction](https://arxiv.org/abs/1910.09677) from multiple worldtubes, checking initial transients, angular resolution, and a common asymptotic frame. Track integrated news flux and Bondi mass loss for each row. Require all three pairwise history contrasts among 00, 01 and 10 to exceed extraction uncertainty in a preselected radiation channel, while receiver leakage remains below tolerance. Compare with direct-launch and no-pump controls and isolate the retarded-time window causally accessible to the interaction. Finally evolve a parent and two children on a common constraint-consistent spacetime with fresh identical auxiliaries. Test all 16 combinations of the two parent inputs and two independent child partners, with no rescaling, decoded bits or replacement packets between gates. Only this step directly tests whether the fields can drive another gate.
