# Can a delayed pump improve both children?

**Decision.** No tested phase pair passes the two-port restoration test. At 16 cells per unit the pump increased the signed projection toward the intended child by 31–46%, depending on phase and port. Yet the norm of the part requiring both bits fell by about 1%. The receiver error was over 41 times the target norm. These are finite-grid observations. The experiment found no reliable physical gain law.

[Paper, Sections 48–53](../paper/GravityComputer.pdf) · [Measurements](../results/delayed.json) · [Audit table](../results/delayed_summary.txt) · [Linear calibration](../results/dispersion.json) · [Timing SDK](TimingSDK.md) · [Related research](Connections.md)

![Exact and discrete central signals at 16 cells per unit, then signed child projections on three matched grids](delay.svg)

Left, an exact free wave, the sampled prediction of the finite-difference scheme and measurements of a very weak pair with opposite signs. The weak signals follow the numerical prediction closely. Right, the range over both ports and four fixed phase pairs at each resolution. The desired coefficient is 0.5. The bars show measured ranges, with no statistical interpretation.

## What would constitute success?

Test whether we can give the data time to reach a common region, change the interaction with two auxiliary pulses, and send two correctly shaped outputs downstream. Use the *same* auxiliary setting for all four data words. A fixed receiver should see the complete child template to within 0.064 relative error for every word and both ports. A necessary condition is a signed mixed projection between 0.436 and 0.564. Regular dispersal, perturbation tolerance, a separate radiative record, and all 16 actual forks are additional conditions in the [full protocol](Critical.md). This experiment screens out the tested launches before those stages.

## Establish the starting point

We rechecked the [strong central pulse](Adaptive.md) before changing it. The [equation audit](EquationsAudit.md) evaluates the full Ricci tensor directly from the numerical accelerations at a point. Synthetic constrained data, generic metrics, deliberately broken constraints and direct Newton sums exercise different possible errors. We also measured the spatial Hamiltonian H and momentum M constraints on stored *evolved* fields. These use the spatial Ricci tensor and covariant derivatives of K, separately from the reduced spacetime equation.

The table uses word 00, strength 2,500, time 1/16 and physical-volume root mean squares inside radius 0.5. For each deformation move the fitted radii both inward and outward by the specified percentage. Require both inner expansion maxima negative and the outer outgoing minimum positive. The [surface solver](Horizon.md) checks separate angular points after fitting.

| Cells per unit | RMS H | RMS M | Relative H | Relative M | Deformations passing |
|---:|---:|---:|---:|---:|---|
| 16 | 0.34260 | 0.13663 | 0.14657 | 0.04654 | 4% |
| 24 | 0.12400 | 0.04294 | 0.05237 | 0.01436 | 1%, 2%, 4% |
| 32 | 0.04944 | 0.01588 | 0.02083 | 0.00530 | All four |
| 40 | 0.02255 | 0.00708 | 0.00949 | 0.00236 | All four |
| 48 | 0.01153 | 0.00358 | 0.00485 | 0.00119 | All four |

The fourth displacement is 6%. The coarsest fit fails the angular residual tolerance even though one deformation passes. The three finest grids reinforce the early trapping warning. Constraint residuals have different units from null expansions and cannot be substituted as their error bars. These calculations leave strict stability and event horizon formation open.

## Change the geometry without leaking signs

The [launch](../experiments/localized/delayed.py) places two unit data supports at x = ±1.5 and two half-unit pump supports at z = ±D with D = 1.25 or 1.5. The 3D support distances exceed the sums of the radii. A concentric shell at the same distance would meet the data supports. Avoiding those intersections removes pointwise cross terms in the Hamiltonian source. This matters because the conformal solve has a long-range field.

Use the two data polarizations and coefficients in [the phase-coded receiver](../experiments/localized/receiver.py) with ε = 0.01. The pumps have equal magnitude 2p with p = 3 and polarization (Tₓ − Tᵧ)/√3. In order from the negative to the positive end of each axis let a,b be the data signs and c,d the pump signs. Bit 0 means +1. For each setting solve the scalar elliptic equation on the entire source box and share the resulting spatial metric across all signs. Recompute it for changes of amplitude, geometry or erasure. Displaced compact extrinsic-curvature data generally launch waves in both directions.

All 16 words evolve independently on the same uniform Cartesian grid so no phase intervention changes the mesh. The physical box is 6 × 9 × 6 with frozen outer layers. The 15 intermediate times are j/8 for j = 1 through 15. The final time is 1.97. In each interval take the ceiling of duration × cells per unit / 0.30 equal Runge–Kutta steps. We require finite fields, positive spatial pivots and −g₀₀ above 10⁻⁸ at checkpoints. Save the central K tensor inside radius 3/8 for every word and the complete K tensor in the two receiving balls at the last time. The four pump-off rows at each resolution provide matched controls.

### When can the signals meet?

The [flat-space derivation](TimingSDK.md) gives first common access in a centered ball at time max(0.5, D − 0.5). At D = 1.25 the ball time is 0.75 and the radius 3/8 sphere time is about 0.805. The closed-support boundary carries zero initial amplitude. Overlap of causal futures alone says nothing about the actual signal. In the flat direct solution, for example, D ≥ 3 gives no simultaneous nonzero data and pump contributions at the origin.

Using sampled directional speeds on the two endpoints of each interval gives a projected arrival budget of 0.74697 for 0000 at n = 16. Moving the pumps to D = 1.5 moves the estimate from 0.74760 to 0.99736 at n = 12. This calculation covers a single sign configuration. Certifying exclusion would require full bounds between samples, in the exterior and across all needed words.

For each point, form signed averages of K over the 16 rows before taking norms. The 1111 mask multiplies each field by abcd. Its peak spatial RMS over time was 1.44, 2.79 and 3.10 times 10⁻¹² at n = 8, 12 and 16. Halving ε on the middle grid reduces that maximum by about four. This trend cannot establish the continuum value of such a small signal. A response even in pump sign can still contribute to the two-data coefficient.

The archived `joint` diagnostic takes the minimum over the four single-sign contrast norms normalized by ε or p at each cell, then the maximum over the central ball. It measures joint sensitivity across interventions. At t = 0.5 it drops from about 8 × 10⁻⁶ to 3 × 10⁻⁸ under refinement. The numerical stencil has a wider domain of dependence than physical light. A nonzero early sample cannot establish early propagation or communication.

## Is the central pulse resolved?

The [exact calibration](Connections.md#a-signed-calibration-at-the-origin) uses Kirchhoff’s formula. For one positive pump at z = +D, the exact first-order Kₓᵧ/p at the origin at t = D = 1.25 is −124/(1875√3) ≈ −0.038182098. Equal pump signs cancel the linear field at the origin by inversion. Opposite signs add. The weak controls erase the data, re-solve the constraints, and divide the result for c = −1 and d = +1 by 2p. The finite-strength column uses the difference of those two opposite-phase orderings divided by 4p, averaging over data signs.

| Cells per unit | Discrete linear response | Error at t = D | Finite strength | Max absolute linear trace error |
|---:|---:|---:|---:|---:|
| 8 | −0.005496 | 85.61% | −0.004783 | 0.032686 |
| 12 | −0.018414 | 51.77% | −0.016537 | 0.024346 |
| 16 | −0.030595 | 19.87% | −0.028222 | 0.009861 |
| 24 | −0.036944 | 3.24% | — | 0.001821 |
| 32 | −0.037804 | 0.99% | — | 0.000572 |
| 40 | −0.038028 | 0.40% | — | 0.000236 |
| 48 | −0.038108 | 0.19% | — | 0.000114 |

**The distance control also changes the amplitude.** Moving D from 1.25 to 1.5 at fixed p weakens the exact central signal at t = D by 16.46%. The [amplitude-matched control](TimingSDK.md#match-the-central-amplitude-at-two-distances) cancels that difference analytically. At 12 cells per unit the two predictions still differ by 11.10% after that correction. This is a linear calibration. The nonlinear distance runs kept p fixed.

The [Fourier calculation](../experiments/localized/dispersion.py) applies the fourth-order Laplacian symbol and exact Runge–Kutta polynomial to the discrete seed on a periodic box of side 5. It includes cubic interpolation from 64 neighboring cells. A direct real-space update agrees within 2 × 10⁻¹⁴ at n = 8. Enlarging the spectral box to side 6 changes the 16-cell linear trace by less than 10⁻¹⁰. At p = 0.001 the nonlinear code agrees with the discrete prediction within 6.3 × 10⁻¹⁰ at all 15 sampled times across the three shared grids. Halving this small amplitude at n = 12 decreases the peak discrepancy by about four. These checks distinguish discretization error from a change caused by the nonlinear equations.

At t = 0 the pump-region relative Hamiltonian residuals are 0.217, 0.173 and 0.150 on the three nonlinear grids. The peak absolute central RMS H over seven checkpoints is 0.0336, 0.0229 and 0.0430. This does not converge monotonically. No local marginal surface passed the search in the 0000 branch at the three centers and times 0, 1.25 and 1.97. The local graph ansatz, sparse times and modest resolutions leave global regularity unresolved.

## Test the two outputs

Fix c,d. Let X be the sampled tensor at one port, T the width-0.5 translated first-input template and Y = (−1 − a − b + ab)/2. The target is εYT. Define

    M = (X₀₀ − X₀₁ − X₁₀ + X₁₁)/4
    q = ⟨M,T⟩/(ε‖T‖²)       m = ‖M‖/(ε‖T‖)
    E = ‖X − εYT‖/(ε‖T‖).

These are sampled Euclidean tensor norms over all points and nine entries per point in the same coordinate frame. Form the worst E over both ports and all four data words at each phase. There is no fitted rescaling or clock adjustment.

| Cells per unit | Pump-off q × 10⁸ | Pumped q × 10⁸ | Pump-off m × 10⁶ | Maximum pumped m × 10⁶ | Worst E by phase |
|---:|---:|---:|---:|---:|---:|
| 8 | 1.348 | 1.522–1.823 | 1.348 | 1.332 | 33.87–34.29 |
| 12 | 1.089 | 1.354–1.588 | 1.371 | 1.357 | 41.94–42.05 |
| 16 | 1.006 | 1.322–1.471 | 1.393 | 1.381 | 41.75–41.80 |

The rotation (x,y,z) → (x,−y,−z) preserves both data polarizations and the child template. It exchanges the pumps and the two ports. Hence q₋(c,d) = q₊(d,c). The [raw-field check](../experiments/localized/rotation.py) tests the rotation of every tensor component. The largest relative discrepancy was 1.60 × 10⁻¹⁵. Projecting the mixed tensor and mixing the scalar projections agree within 4.9 × 10⁻¹⁶. This cross-check addresses subtraction order and symmetry. Both calculations still share the grid error.

**A conditional gain requirement.** Across all 28 fixed pumped settings, m ≤ 1.382 × 10⁻⁶. A common affine correction with gain G can supply at most Gm of the desired 0.436 minimum contrast, since the offset cancels. Even allowing m up to 1.45 × 10⁻⁶, gain 300,000 supplies only 0.435. See the [finite arithmetic and assumptions](TimingSDK.md#what-would-a-downstream-linear-amplifier-have-to-do). The result concerns a single sampled port and a fixed affine map. It leaves nonlinear operations, other input families and other measurement times open.

## Next decisive experiment

Calibrate the entire waveform first. A proposed threshold is a maximum absolute error over the 15 linear samples below 1% of their exact peak. The first tested resolution satisfying that criterion is 40 cells per unit. Use this as a target for refined patches around the traveling pumps, compare a larger domain and a second slicing, and require convergent H and M in the pump, interaction and receiver regions. Then retest the signed projection, mixed norm and child errors together. The [opposite-word refinement](PortModes.md) checks this resolution target on a restricted pair. The [research connections](Connections.md) explain why a curvature peak, a projected quadratic interaction and a working cascade require separate evidence.

## Reproduce

The 128 evolutions comprise 48 pumped words and 12 data-only words on three resolutions, four additional 16-word controls, and four weak calibrations. Controls halve the Courant limit or enlarge each half-width by one at n = 8, move D to 1.5 or halve ε at n = 12. The archive also contains a separate reanalysis of the central-pump snapshots. The full replay regenerates those snapshots with five short 00 runs.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
python3 experiments/localized/check_equations.py
python3 experiments/localized/adm_residual.py
python3 experiments/localized/check_delayed.py
python3 tools/delay_audit.py --full
python3 -m unittest discover -s tests
python3 tools/check_proofs.py
~~~

Use NumPy and SciPy as in [Reproduction.md](Reproduction.md). Recompute the linear table with `python3 experiments/localized/dispersion.py --full`. To regenerate raw fields and summaries from the checkout with a CUDA compiler and a fresh directory, run

~~~bash
export SOLVER_DIR="$(mktemp -d)"
nvcc -std=c++17 -O3 -arch=native -Xcompiler=-fPIC -shared \
  experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"
bash experiments/localized/delayed_cases.sh "$SOLVER_DIR/raw"
~~~

The measurements used an NVIDIA GB10, CUDA 13, NumPy 2.4.1 and SciPy 1.17.1. The CPU compiler command is in [the one-interval check](Adaptive.md#one-interval-check-on-a-second-backend). The [case script](../experiments/localized/delayed_cases.sh) saves sampled fields locally. The repository includes the measured diagnostic tables and code to regenerate the large fields. The audit checks the recorded pattern. Differences across platforms should be assessed before drawing a physical conclusion. The plot can be regenerated with `python3 tools/delay_plot.py` and Matplotlib.
