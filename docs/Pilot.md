# Vacuum amplification on DGX1

Can a small input direct enough of a strong auxiliary wave into two reusable NAND outputs? We found a measurable change in one projection and a warning sign for trapping at much higher pump strength. **We found no reusable gate and no resolved collapse threshold.** The experiments use different strengths and times. Combining their positive observations into a claim about one spacetime would be invalid.

![Expansion extrema around the isolated pump and half-width child projections in a separate receiver experiment](critical.svg)

[Goal and decision rules](Critical.md) · [Source data](../results/critical.json) · [Audit](../results/critical_summary.txt) · [SDK](CriticalSDK.md) · [Paper](../paper/GravityComputer.pdf)

## Experiment 1. Does any child receive a stronger useful signal?

We reproduced the central R pump at strength p = 1 on grids of 8, 12 and 16 cells per unit. We ran p = 10 with all four sign combinations and with both data seeds erased. The pump-off baseline uses the same [archived settings](../results/pump.json). Each four-row measurement uses the same time 1.97, Cartesian frame, receiver balls centered at y = ±1.5, nominal launch ε = 0.01 and first-input template. Nothing is retuned per word or port. The [signed coefficient q](Diagnostics.md) must be between 0.436 and 0.564 for the proposed 6.4% tolerance. The largest error E uses the complete sampled extrinsic curvature tensor at one time. Success on these samples alone would be insufficient.

| Width | p | q at 16 cells per unit | E | Best equal-level scalar / ε |
|---:|---:|---:|---:|---:|
| 1 | 0 | +1.23 × 10⁻¹⁰ | 1.022 | 6.393 × 10⁻⁶ |
| 1 | 1 | −2.88 × 10⁻¹⁰ | 7.268 | 6.392 × 10⁻⁶ |
| 1 | 10 | −1.61 × 10⁻⁸ | 90.179 | 6.211 × 10⁻⁶ |
| 0.5 | 0 | +1.006 × 10⁻⁸ | 1.007 | 2.780 × 10⁻⁶ |
| 0.5 | 1 | +1.061 × 10⁻⁸ | 2.035 | 2.776 × 10⁻⁶ |
| 0.5 | 10 | +4.497 × 10⁻⁸ | 36.342 | 2.502 × 10⁻⁶ |

At half width, p = 10 increased q by at least 2.90 × 10⁻⁸ across the grids. This exceeds the sum of the two grid ranges, 6.30 × 10⁻⁹. The value remains roughly eleven million times smaller than the ideal 0.5. At unit width the change has the opposite sign. Both ports agree at displayed precision. They are related by symmetry, so this is a cross-check within one geometry. The relative harmonic constraint diagnostic at p = 10 fell from 0.130 to 0.0187 with refinement. Grid spread is an empirical comparison, with no validated continuum uncertainty.

### Does the increase survive the controls?

We repeated matched p = 0 and p = 10 runs at half receiver width, varying one parameter at a time. The entries are the pumped minus unpumped q, multiplied by 10⁸.

| Setting | 8 cells per unit | 12 cells per unit |
|---|---:|---:|
| Nominal | 2.90102 | 3.44719 |
| Input amplitude 0.005 | 1.45052 | 1.72361 |
| Maximum time step halved | 2.94177 | 3.46062 |
| Boundary one unit farther | 2.90102 | 3.44719 |

The increase survived both numerical controls. Halving the input approximately halved the normalized increment. The absolute interaction therefore fell by about four, consistent with the quadratic bottleneck. Two amplitudes cannot establish a scaling law.

### Could perfect removal of the pump fix the error?

At p = 10 and n = 16, erasing both data waves leaves the unit-width field norm at 1.00001665 times the live 00 norm. Equal norms alone say little about shapes. Give an observer the freedom to subtract **any one vector C common to the four rows**, chosen separately at each port after observing them.

Write eᵢ = Xᵢ − Yᵢ εT for target residuals. Two copies of the triangle inequality bound the best worst-case error from below by half the distance between e₀₀ and e₁₁, in units of ε‖T‖. Try their midpoint as C. If the other two residuals lie inside this ball, the bound is attained. This happens numerically at both ports on all three p = 10 grids and both widths.

| Width | Best worst error, n = 8 | n = 12 | n = 16 |
|---:|---:|---:|---:|
| 1 | 1.022610 | 1.021400 | 1.021394 |
| 0.5 | 1.007303 | 1.007120 | 1.007070 |

Even ideal common subtraction leaves over 100% relative error in at least one row. This is a limit on additive background removal for these measurements. A nonlinear physical routing stage lies outside the argument.

## Experiment 2. When do both light expansions turn negative?

The short-time [driver](../experiments/localized/focus.py) solves the isolated R-pump constraint by damped fixed-point iteration and evolves the reduced harmonic equations. It checks four coordinate spheres of radii 1/8, 1/4, 3/8 and 1/2. Let γ be the spatial metric, D its connection, K the extrinsic curvature with the sign in evolution.py, and s the outward unit normal obtained by normalizing the spatial gradient of r. With P the inverse induced metric on the sphere, compute

    Pⁱʲ = γⁱʲ − sⁱsʲ
    H = Pⁱʲ DᵢDⱼr / ‖Dr‖
    θ₊ = H − Pⁱʲ Kᵢⱼ       θ₋ = −H − Pⁱʲ Kᵢⱼ.

Spatial differences use a fourth-order centered stencil. The diagnostic interpolates the metric and first derivatives trilinearly before contraction. Each sphere uses N Gauss–Legendre nodes in the cosine of the polar angle and 2N azimuths. Archive entries give minimum and maximum θ₊ followed by minimum and maximum θ₋. A closed future-trapped surface needs both expansions strictly negative **everywhere**. A finite sample cannot prove it.

At radius 3/8 and time 1/4, with N = 24 on the 32 grid, the isolated pump gave the following maxima.

| p | Maximum θ₊ | Maximum θ₋ |
|---:|---:|---:|
| 1,500 | +0.07876 | −0.32534 |
| 2,000 | +0.00322 | −0.20042 |
| 2,500 | −0.04314 | −0.12105 |
| 3,000 | −0.07412 | −0.06638 |

The change between 2,000 and 2,500 concerns one radius, slice and sampling rule. At p = 2,000 even an accurate positive maximum would leave other surfaces and later times untested. There is no lower dispersal endpoint. We have no basis to bisect a physical collapse threshold.

At p = 3,000 the finest spatial grid gives maxima −0.07193 and −0.06573 at N = 48. Going from 34 to 67 time steps changes each by less than 10⁻⁷. Increasing the cube side from 3 to 4 at N = 24 changes each by less than 10⁻¹¹. Angular sensitivity is larger. The 16-cell inward maximum at N = 24 is only −0.00883. Treat these as numerical warning signs.

### Test with both data seeds present

At p = 2,500 the [three-seed driver](../experiments/localized/loaded.py) solves the constraint on the full source box. The supports are disjoint, so all four words have equal mass and use one common metric. Each row then evolves independently to time 1/4 on a box of size 6 × 3 × 3. We use the worst angular value over all four words on the radius 3/8 sphere.

| Cells per unit | Estimated ADM mass | Relative initial Hamiltonian defect | Maximum θ₊ | Maximum θ₋ | Relative harmonic constraint |
|---:|---:|---:|---:|---:|---:|
| 16 | 0.798428 | 0.01056 | −0.04201 | −0.06150 | 0.000732 |
| 24 | 0.798574 | 0.00529 | −0.04402 | −0.11191 | 0.000202 |
| 32 | 0.798595 | 0.00230 | −0.04314 | −0.12105 | 0.0000735 |

The isolated pump already gives the same signs. We conservatively exclude this setting from a regular gate search. At flat propagation speed a point on this sphere cannot receive signals from both input supports before √(1.5² + 0.375²) − 1 ≈ 0.546. That estimate suggests an early focus. Actual causality requires following the null cones in the evolved geometry.

### Solver validation and stopping rule

Flat space gives θ± = ±2/r. On a Painlevé–Gullstrand Schwarzschild slice with 2M = 3/8 the exact expansions are 2(±1 − √(2M/r))/r. The [operator test](../experiments/localized/check_focus.py) samples inside, on and outside the horizon. The maximum absolute errors are 0.05978, 0.01560 and 0.00355 at 32, 64 and 128 cells per unit. This tests the measurement on supplied slices. It does not evolve a black hole.

The isolated sweep runs 7 strengths on 3 grids, checking every 0.25 through 0.75. The spatial Cholesky pivots squared and −g₀₀ must exceed 10⁻⁸ over the returned grid. The latter is an extra domain restriction for the unpivoted kernel. The reported harmonic ratio uses a unit central ball. Checks are at returned states only. Thirteen of 21 profiles stopped early due to nonfinite fields or metric checks. Even p = 30 failed on the coarsest resolution and survived the finer ones. A separate kernel error on the 24-cell loaded job caused a restart from initial data. The archive retains the completed retry, with no physical inference from the failed launch.

The kernel uses a uniform grid and frozen outer layers. It lacks adaptive resolution, a general horizon finder, and a complete convergence study of constraints throughout the evolution. All physical classifications remain unresolved. The priority is to track the foci through the numerically inaccessible range with an independently validated adaptive formulation, then delay the pump so that both data signals can reach the interaction region. See the [acceptance tests](Critical.md).

## Reproduce

The [archive](../results/critical.json) includes 123 evolution attempts across 33 records. The seven-strength sweep used 21 trajectories. Refining four strengths used 12, plus three angular, time and domain controls. The loaded test used 12. Receiver runs used 24 live trajectories and three erased ones. Sensitivity tests used 48. The count includes early stops and excludes the aborted job. The pump-off baseline for the nominal comparison is read separately from the [75-run archive](../results/pump.json).

From the checkout, install NumPy and SciPy as in [Reproduction.md](Reproduction.md). Use the following commands for archived checks and a fresh run. The measurements used an NVIDIA GB10, CUDA 13, NumPy 2.4.1 and SciPy 1.17.1.

~~~bash
python3 experiments/localized/check_focus.py
python3 tools/critical_audit.py
export SOLVER_DIR="$(mktemp -d)"
nvcc -std=c++17 -O3 -arch=native -Xcompiler=-fPIC -shared \
  experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"
bash experiments/localized/critical_cases.sh "$SOLVER_DIR/raw"
python3 tools/critical_audit.py --collect "$SOLVER_DIR/raw" --save "$SOLVER_DIR/report.json"
~~~

A CPU alternative is `g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fopenmp -fPIC -shared experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"`. The plot is included. Rebuilding it with `python3 tools/critical_plot.py` additionally requires Matplotlib. Verification checks the saved numerical results and regenerates the independent expansion checks. It does not repeat the DGX1 sweep.
