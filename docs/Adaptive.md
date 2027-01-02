# Can the data arrive before the pump focuses?

**Result.** We exclude the simultaneous launch at pump strength 2,500 from the regular gate search. By coordinate time 0.0625 an independent calculation found a distorted marginal surface candidate, a slightly smaller surface with both future expansions negative, and a slightly larger one with positive outgoing expansion at every sampled angle. The same warning survived removal of both input waves. The nearest sampled ray was still outside the largest fitted radius. The data support a focus driven by the pump itself. They leave the collapse threshold and the fastest causal path unresolved.

[Technical supplement](../paper/Supplement.pdf) · [Full measurements](../results/adaptive.json) · [Audit output](../results/adaptive_summary.txt) · [Horizon method](Horizon.md) · [Rays](Rays.md) · [SDK](CausalSDK.md) · [Proofs](../formal/Causal.lean)

## Experiment goal

Test whether **one finite vacuum launch can stay regular long enough for both input signs to influence a common interaction region**. The target is a necessary timing condition for amplification. Hold the incoming waveform, launch separation, gauge and mesh schedule fixed across the four words. Compare three or more spatial grids, vary the time step and snapshot spacing, test the surface geometry independently of the fixed sphere, and remove both inputs as a control.

- Exclude a setting from a regular gate search if a reproducible marginal surface with nearby trapped samples appears before credible common influence, including when the inputs are absent.
- Leave a run unresolved if the state fails numerical checks, a search misses a surface, or grid and timing controls disagree. Never use such a run as a dispersal endpoint.
- Advance a setting to the [gate tests](Critical.md) only after establishing regular dispersal and common causal access. A successful device must still deliver two restored waveforms to identical children, isolate history in radiation and survive perturbations at that same setting.

## What the measurements separate

![Sampled fitted surface radii and closest ray through time 0.5](adaptive.svg)

Word 00 at 32 cells per unit, strength 2,500. The bars span the fitted radii at each accepted time on the 1/16 grid. The curve follows the running minimum of radius over 34 rays from the input supports. The band guides the eye. The bars and rays can refer to different angles. Their intersection on this graph cannot establish spacetime contact. The dashed line is the separate sphere used by the fixed-radius test.

### A fixed sphere misses the early warning

At time 1/16 on the 32-cell grid the largest outgoing and ingoing expansions on the sphere of radius 0.375 were **+0.02045 and +0.09113**. Both signed maxima first became negative together at 3/16 on this time grid. The independent finder already saw a candidate *outside* that sphere at 1/16.

The [surface solver](Horizon.md) fits all 81 real spherical harmonics through degree eight. It uses a different interpolation and curvature calculation from the sphere screen. We require a projected residual at most 10⁻⁸, a maximum absolute outgoing residual at most 0.01 on 1,081 additional directions, and a negative maximum ingoing expansion whose magnitude exceeds that residual. This operational rule has no continuum error guarantee. At fixed time 1/16 the following are the 00 measurements.

| Cells per unit | Fitted radius range | Area | Max abs θ₊ | Max θ₋ | Status |
|---:|---:|---:|---:|---:|---|
| 16 | 0.40956–0.42621 | 32.03116 | 0.016914 | −0.03863 | Unresolved |
| 24 | 0.40925–0.42458 | 32.05051 | 0.004393 | −0.04309 | Candidate |
| 32 | 0.40929–0.42457 | 32.05369 | 0.000889 | −0.04404 | Candidate |
| 40 | 0.40929–0.42462 | 32.05436 | 0.000358 | −0.04479 | Candidate |
| 48 | 0.40929–0.42462 | 32.05458 | 0.000152 | −0.04490 | Candidate |

At n = 48, scaling the fitted radii by 0.96 gave maxima −0.01857 and −0.02380. Scaling by 1.04 gave a minimum outgoing expansion of +0.01869. The area gives √(A/(16π)) ≈ 0.798565 against an estimated initial ADM mass 0.798602. This comparison checks scale only. Assigning either value to a final black hole would require more evidence.

**Controls.** All four words agree on the classification at n = 16, 24 and 32 respectively. At n ≥ 24, seeds 0.38 and 0.52 recover the same branch as 0.45 for word 00 at 1/16. Increasing the degree to 12 changes the largest sampled radius by less than 0.00003. The validation residual sometimes increases. On the 32-cell grid fixing the patch, reducing the Courant limit from 0.24 to 0.12, increasing the snapshot rate fourfold, or erasing the data alters the fitted maximum by less than 4 × 10⁻⁹ individually. Erasure recomputes the elliptic initial metric and changes the mass slightly. These differences are much smaller than the variation across grids.

### When does the warning appear?

We also sampled word 00 every 1/64 at 24, 32, 40 and 48 cells per unit. At launch, the fitted surface lacked a strictly negative ingoing expansion. By 1/64 all four grids returned candidates. A stronger test asks for *both* negative expansions just inside, at 96% of the fitted radius. The inner outgoing maximum was negative throughout this check. The inner ingoing maximum changed sign.

| Time | n = 24 | n = 32 | n = 40 | n = 48 |
|---:|---:|---:|---:|---:|
| 1/64 | +0.02463 | +0.02065 | +0.01752 | +0.01663 |
| 2/64 | +0.01178 | +0.00597 | +0.00355 | +0.00288 |
| 3/64 | −0.00148 | −0.00824 | −0.01022 | −0.01061 |
| 4/64 | −0.01537 | −0.02210 | −0.02395 | −0.02380 |

At 3/64 all four samples have the desired signs, with a small coarsest margin. We use 4/64 for the primary comparison with controls. These times depend on slicing, the radial offset and the sampling schedule. They do not date formation of a horizon. The solver searches a single star-shaped surface around the origin. It cannot certify outermost status or rule out disconnected components. An event horizon requires global information.

### How close did the inputs get?

Each input is supported on a unit ball centered at x = ±1.5. We follow [17 future null normals per facing cap](Rays.md), starting at the support boundaries where the input amplitudes vanish. No tracked ray exited the crop. At 1/16 the nearest ray reached radius 0.48108 at n = 32, outside the entire sampled fitted range. The earliest fixed-sphere crossings on the left were 0.427622, 0.427360, 0.427258 and 0.427233 at n = 16, 24, 32 and 40. The right values agree to six decimals. At n = 32 nine rays per side hit that sphere by time 0.5. Crossing on opposite sides cannot demonstrate influence at a common event.

The [causal SDK](CausalSDK.md) also checks a sufficient condition for **exclusion**. In each time slab bound dx/dt and −dx/dt by the corresponding directional cone extrema −βˣ + α√γˣˣ and βˣ + α√γˣˣ, maximized over all relevant points. We measured grid maxima on both levels, then used the larger of each pair of endpoint values. These data omit space and time between samples and the exterior. Treat the following calculation as a sensitivity test.

At n = 24 through 48 the sampled speeds were below 0.83 at the first two standard checkpoints and the largest sampled fitted radius at 1/16 was below 0.425. Allow a further 0.20 in speed and 0.010 in radius. **If** the enlarged bounds cover the true geometry, all relevant paths and the complete time interval, each input is still short of that target by at least

    0.5 − (0.425 + 0.010) − (0.83 + 0.20)/16 = 1/1600.

The [Lean result](../formal/Causal.lean) checks finite path arithmetic with this allowance. The sampled values cannot establish the hypotheses. Using just endpoint estimates through time 0.5 on grid 32 gives a projected gap of 0.17068 between the two inputs. A rigorous conclusion requires error bounds on all slabs, including possible transverse detours and boundary influence.

## Evolution and scope

The [driver](../experiments/localized/adaptive.py) loads the [three disjoint transverse traceless seeds](../experiments/localized/loaded.py) with input amplitude 0.01. The R pump is centered at the origin with half the unit support radius. Its amplitude multiplier is 2p. Zero input amplitude erases both signs. The Hamiltonian source is independent of signs. We solve for the initial conformal field separately on a 6 × 4 × 4 parent box and a 6 × 3 × 3 fine box using the common 5 × 2 × 2 source region. Initial relative Hamiltonian defects at p = 2,500 decrease from 0.01056 at n = 16 to 0.000572 at n = 48.

This is **one-way 2:1 refinement**. A centered fine cube at spacing 1/n and the full parent share each fourth-order Runge–Kutta stage. The coarser solution supplies two fine ghost layers by degree-five interpolation. There is no feedback into the parent. Its outer layers are frozen. At each checkpoint we tag the parent cells in the central unit half-width cube where any spatial metric time derivative reaches 8% of the cube peak. Add a 0.8 buffer to the maximum tagged coordinate extent, round up to a multiple of four cells across, retain at least n+2 fine cells per half-width, and leave four parent cells per face for interpolation. On growth, prolong the parent and preserve the evolved overlap excluding stale ghosts. The first row fixes the schedule for the remaining words.

For example, at n = 32 the signed runs used side lengths 76, 76, 76, 76, 76, 72, 72, 68 over eight intervals. The fixed control kept 96. The standard step count per interval is the ceiling of n/(16 × 0.24). At each returned state we require finite fields, spatial Cholesky pivots squared and −g₀₀ above 10⁻⁸ on the parent and evolved fine interior. Measure the relative harmonic residual in the central radius 0.625 ball. At 1/16 it fell from 1.72 × 10⁻⁴ to 3.28 × 10⁻⁶ across n = 16 to 48. At 1/4 the four extrema on the fixed sphere agree with the [uniform loaded test](Pilot.md) within 4 × 10⁻⁷ across all shared grids and signs. These checks leave possible boundary effects and accumulated constraint error open.

**Run inventory.** The [archive](../results/adaptive.json) contains 36 trajectories in 27 records with 296 valid checkpoints including initial slices. It includes 12 signed runs through 0.5 at p = 2,500, 15 single-word controls at p = 10, 1,000, 1,500, 2,000 and 3,000, and nine resolution, time, patch and erasure controls. The 40-cell standard run continues to 0.5. The 48-cell run targets the early slice only. Eight single-word runs stopped at metric checks. The count covers the retained measurements. Preliminary runs were repeated after correcting a mixed shift term in the speed diagnostic. The saved results use the full tensor contraction checked against 100 direct inversions.

At p = 10 no local candidate was detected by time 0.5. At 1,000 only n = 32 gave a candidate by the last valid slice, and all three runs stopped. At 1,500 and 2,000 detection times and solver survival depend on resolution. At 3,000 the n = 24 and 32 grids both gave early candidates. None establishes a dispersal endpoint or warrants fitting a critical exponent.

## A test of delayed focusing

A concentric shell at the desired distance would intersect the data supports. The [displaced-pump experiment](Delayed.md) instead uses two weaker compact pulses with independent signs. The common metric survives every sign change. The pulses launch waves in both directions. Calibration against a flat wave shows substantial dispersion at the available nonlinear resolutions, and all tested settings fail the two-child test.

Resolve each traveling pulse against the exact calibration and re-solve the joint constraints for any change of geometry. Track multiple curvature centers with moving patches and a second slicing. Compare an enlarged outer domain, constraint residuals, and upper and lower arrival estimates for the same region. Reject early trapped samples. Seek a common region influenced by both inputs **before** focusing, then verify regular dispersal in all four words. Only a surviving setting should enter the perturbation, child-waveform and radiative-history tests.

## Reproduce

From the checkout with NumPy and SciPy installed, check the archive and run the analytic tests.

~~~bash
export OPENBLAS_NUM_THREADS=1
python3 experiments/localized/check_adaptive.py
python3 experiments/localized/check_mots.py
python3 experiments/localized/check_rays.py
python3 tools/adaptive_audit.py
python3 -m unittest discover -s tests
python3 tools/check_proofs.py
~~~

For a fresh run, use a new directory with several GB free. Measurements used one GPU with CUDA 13, NumPy 2.4.1 and SciPy 1.17.1.

~~~bash
export SOLVER_DIR="$(mktemp -d)"
nvcc -std=c++17 -O3 -arch=native -Xcompiler=-fPIC -shared \
  experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"
bash experiments/localized/adaptive_cases.sh "$SOLVER_DIR/raw"
python3 tools/adaptive_audit.py "$SOLVER_DIR/raw/summary.json"
~~~

For a CPU build replace the compiler command with the one in [the uniform study](Pilot.md#reproduce). Each run directory stores metadata and centered 20-field crops of half-width 0.875. The [analysis script](../experiments/localized/analyze_adaptive.py) consumes these crops. The repository ships the full diagnostic tables and regeneration code. The bulk fields are omitted. The audit checks this measured pattern and may flag differences on other backends. Investigate discrepancies before changing tolerances. Use `python3 tools/adaptive_plot.py` with Matplotlib for the figure.

### One-interval check on a second backend

We rebuilt the harmonic solver with GCC and repeated the 24-cell 00 calculation to time 1/16. The five surface measurements differed from the CUDA results by less than 3 × 10⁻¹⁴ each. The minimum ray radii agreed to stored precision. This checks implementation consistency on one short run. The backends share the same evolution equations.

~~~bash
export SOLVER_DIR="$(mktemp -d)" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fopenmp -fPIC -shared \
  experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"
python3 experiments/localized/adaptive.py 24 2500 "$SOLVER_DIR/a24" --intervals 1
python3 experiments/localized/analyze_adaptive.py "$SOLVER_DIR/a24" > "$SOLVER_DIR/one.json"
python3 tools/adaptive_crosscheck.py "$SOLVER_DIR/one.json"
~~~
