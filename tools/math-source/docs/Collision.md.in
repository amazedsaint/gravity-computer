# What actually reaches a child gate?

For input 10, NAND must give 1. The wave convention assigns 1 a **negative** amplitude. At unit launch the two receivers instead see small positive pulses. The sign error is the simplest way to see why this collision fails.

## The experiment

Two localized vacuum seeds start at $`(-1.5,0,0)`$ and $`(1.5,0,0)`$. They use the axes $`(0,0,1)`$ and $`(1,2,3)/\sqrt{14}`$. The metric includes the tail of the [conformal solve](Constraints.md). Each bit flips the phase of one packet without changing the mass. The four vacuum evolutions use the same layout. At harmonic time 2.25, compare the received extrinsic curvature with the same signed template around $`y=\pm1.5`$, at width $`\lambda=1/k`$.

Each entry below is a signed projection $`p`$ at launch amplitude $`\varepsilon=1`$. A fresh copy of the undressed template would have magnitude one. The signs in the column labels identify the two locations.

| Input | Target | 1× lower | 1× upper | 2× lower | 2× upper |
|---|---:|---:|---:|---:|---:|
| 00 | −1 | −0.06510 | −0.05385 | −0.02393 | −0.02002 |
| 01 | −1 | −0.01594 | −0.02823 | −0.00594 | −0.01048 |
| **10** | **−1** | **+0.01539** | **+0.02662** | **+0.00557** | **+0.00959** |
| 11 | +1 | +0.06447 | +0.05220 | +0.02347 | +0.01884 |

These are the finest uniform results at 16 cells per unit radius, giving eight per compressed radius. The relative tensor error inside the balls ranges from 0.9664 to 1.0647 after rounding outwards. None resembles a fresh template. The readout uses fixed coordinates and a specified slice. The calculation does not prepare a child's entire incoming state.

## Is there a two-input interaction?

Subtracting out everything either wave could do on its own leaves

```math
M=(p_{00}-p_{01}-p_{10}+p_{11})/4 .
```

NAND requires $`M/\varepsilon=1/2`$. If every signed reading differs from its target by at most $`\delta\varepsilon`$, the triangle inequality gives $`|M/\varepsilon-1/2|\le\delta`$. In the following table the last four columns show $`10^6 M/\varepsilon`$. The target in these units is **500,000**.

| Cells per unit radius | Amplitude | Max relative harmonic constraint | 1× lower | 1× upper | 2× lower | 2× upper |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 0.02085 | −8.98 | 25.63 | 7.94 | 27.54 |
| 8 | 1 | 0.00762 | −17.98 | 0.99 | −12.77 | −40.96 |
| 12 | 1 | 0.00178 | −19.74 | −6.24 | −20.22 | −67.61 |
| 16 | 1 | 0.00060 | −19.98 | −7.44 | −21.58 | −72.24 |
| 12 | 0.1 | 0.00151 | −2.11 | −1.04 | −2.19 | −7.28 |
| 12 | 3 | 0.00296 | −25.27 | 82.16 | −21.07 | −78.64 |

The amplitude 3 run explores beyond the analytic small-data bound used here. A larger launch can change the sign of a small mixed signal. At amplitude 3 the unit upper response has the desired sign while the lower response has the opposite sign. Both miss the required magnitude by orders of magnitude. Row 10 still fails on both sides.

The [linear calculation](Harmonic.md#an-exact-wrong-sign-result-for-the-tilted-collision) predicts that at low amplitude the left input dominates and gives the wrong sign. At width 1/2 the lower port should approach $`p_{10}/\varepsilon=0.005814479`$ as the amplitude vanishes. At amplitude 0.1 the measured value at 12 cells per radius is 0.005814973. This agreement in one component is not an error estimate. Separately, the [quadratic calculation](Interaction.md) predicts the scale of the mixed response. For example at unit width in the lower ball it gives $`M/\varepsilon^2\approx-2.141\times10^{-5}`$ in the small-amplitude limit. At amplitude 0.1 the evolution gives about $`-2.107\times10^{-5}`$.

## How reliable is the calculation?

The [equations and exact-solution test](Harmonic.md) describe what the code evolves. The box has half-lengths 4, 5 and 4. It uses cell-centered fourth-order spatial differences, classical RK4 with step at most 0.35 cell widths and two frozen boundary layers. The unit-radius backward cones at flat light speed require half-lengths 3.25, 4.75 and 3.25. That observation motivates the box check. It cannot prove isolation at finite mesh spacing or for a curved metric.

- A tilted Kasner solution exercises the nonlinear terms. Halving the spacing from 0.08 to 0.04 reduced the one-step central velocity error from 6.73e−9 to 2.13e−10. This tests the update, independently of the collision.
- At eight cells per radius the symmetric control gives $`|M|\lt10^{-12}`$. Increasing each half-length by one changes the printed tilted projections by at most 1e−11.
- At unit amplitude the initial relative Hamiltonian residual falls from 0.03834 to 0.00236 over the four uniform meshes. The harmonic constraint in the table uses both unit balls at readout. Its maximum decreases by about a factor of three from 12 to 16. A complete time history of the vacuum constraints and an error enclosure remain open.
- The mixed term is a difference between much larger signals. The upper unit reading even changes sign across resolutions. The evidence for a large restoration deficit is stronger than the evidence for particular small mixed coefficients.

### Adaptive refinement

The fixed nested control evolves a separate coarse solution with spacing $`2h`$ and four extra coarse cells per side. At each Runge–Kutta stage, tensor-product degree-five Lagrange interpolation supplies the two fine ghost layers. Both levels use the same time step. The coupling is one-way. Changing to this boundary rule shifts the printed projections by at most 9e−11 at eight cells per radius.

In the adaptive run, split time into four nearly equal groups of steps. At each start tag coarse cells where the largest absolute spatial metric velocity component is at least 0.001 times the global maximum. In each direction take the larger of the tagged extent plus the next time interval and the extent of both receiver balls. Add a buffer of at least five fine cells and half a length unit, rounding up to a centered block inside the original box. Keep overlapping fine values and interpolate newly refined cells from the coarse level. The first row determines a common mesh sequence for all four evolutions. This prevents row-specific changes of grid from contaminating the mixed difference.

At 12 cells per radius the fine region starts at 84 × 72 × 48 and ends at 96 × 96 × 92. Across all 16 projections the largest absolute difference from uniform is 2.66e−9 at that resolution, down from 1.52e−6 at eight. This comparison isolates sensitivity to the patch strategy. Both runs can share a discretization bias.

## Reproduce or challenge this result

The [record](../results/nonlinear.txt) contains 48 row evolutions, with four projections per row. The first command checks the saved output using the standard library. It recomputes the Walsh coefficient, checks that each full waveform error bounds the projection error and compares controls. To generate fresh data, use the next two commands with the [build dependencies](Harmonic.md#run-the-experiment). Omit RUN_CUDA for a slower CPU run.

~~~bash
python3 tools/collision_summary.py
RUN_CUDA=1 bash tools/collision.sh > /tmp/collision.txt
python3 tools/collision_summary.py /tmp/collision.txt
~~~

A useful independent test would keep the same signed initial data and compare a second numerical formulation at matched clocks. Measure the full constraints throughout the domain of dependence. To change the design, vary both source axes or the readout time, then test the sign of row 10 before asking whether a smaller pulse can drive a child.

A shorter spatial template at one time does not establish temporal compression. No far-field extraction or history isolation is measured in this run.
