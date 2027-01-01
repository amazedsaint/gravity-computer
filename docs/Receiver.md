# When does a collision give the right answer?

The two launch sites are centered at (±1.5, 0, 0). The receivers sit at (0, ±1.5, 0). Each detector measures a single projection of the extrinsic curvature at one harmonic time. These finite-radius measurements depend on the slicing. The two ports are related by rotation. Agreement checks the symmetry of the implementation.

Read the [constraint construction](Constraints.md) for the full initial data and [the evolution equations](Harmonic.md) for the solver. The older [one-axis experiment](Collision.md) keeps the left packet fixed. Here we change both.

## Design chosen before the nonlinear test

The launch uses the [two polarizations](NullGeometry.md) D, R with zero linear response. Each input has a local adjustment in the T<sub>z</sub> direction. Let U<sub>θ</sub> =  cos θ D +  sin θ R, and use a sign a = +1 for bit 0, −1 for bit 1, likewise b. For this experiment both launches have equal nominal strength. The combined transverse and trace-free seed is

<p align="center"><img src="equations/4310bf892b470608a868.png" alt="P_(L)=εa(U_(θ)+εηT_(z))_(L),  /  P_(R)=εb(U_(θ+π/2)+εηT_(z))_(R)." width="245"></p>

No offset is added at the receiver. The same launch rule applies to all four rows. Project onto D<sub>λ</sub> = T<sub>z</sub>((x − c)/λ)/λ and define

<p align="center"><img src="equations/6d362f531e0fca9d6df2.png" alt="p=(⟨K,D_(λ)⟩)/(‖D_(λ)‖_(2)^(2)),Q=(10^(6)p)/(ε^(2))." width="281"></p>

The launch polarization D differs from the detector D<sub>λ</sub>. The clock is T = 1.97. For the basic setting use θ = 0, η = −0.0002. For the balanced setting use θ = 0.00285 radians, η = −0.00019665 for every width. This rounds the prediction sin(2θ) = −m/s, η = −m/z<sub>T</sub> from the [quadratic integrals](QuadraticCheck.md) at width one. Calibration at one width gives no equalization guarantee at another.

The [sign proof](FirstContact.md) treats a separate clock just above 5/8 at width 7/8. The proof chooses a positive adjustment there. Values in the tables below are numerical tests at a later time with the opposite adjustment. No near-contact asymptotic is evaluated at 1.97.

## Nonlinear results

With ε = 0.01, one unit in the table equals 10<sup>−10</sup> in p. Negative represents output 1. The numbers use the lower port at 16 grid cells per unit length.

| Setting | Width | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|---:|
| Basic | 1 | −9.484 | −9.608 | −9.515 | 28.613 |
| Basic | 0.75 | −3.781 | −11.618 | −11.546 | 26.951 |
| Basic | 0.5 | −3.131 | −3.140 | −3.112 | 9.386 |
| Balanced | 1 | −18.458 | −18.900 | −18.807 | 19.003 |
| Balanced | 0.75 | −12.306 | −20.400 | −20.327 | 17.912 |
| Balanced | 0.5 | −7.473 | −7.587 | −7.559 | 4.835 |

At unit width the balanced values have a largest-to-smallest magnitude ratio of about 1.030. The measured mass in geometric units is approximately 6.24224 × 10<sup>−8</sup> per run. All four signs use the same initial metric. The report compares the two ports before rounding. Their largest discrepancy across the 88 runs is below 1.3 × 10<sup>−9</sup> in Q. This is a symmetry check, independent of accuracy against a continuum solution.

For a full pulse require K on the receiving ball to resemble εyD<sub>λ</sub> for y = (−1, −1, −1, +1). The stored rms column is ‖K‖<sub>2</sub>/‖D<sub>λ</sub>‖<sub>2</sub>. Thus &#124;p&#124;/rms is the absolute cosine with the desired tensor. At unit width for the balanced table its maximum is below 9.32 × 10<sup>−7</sup>. The worst relative tensor error is 1.02062. Even a freely chosen scalar gain leaves the orthogonal modes. No radiation history has been identified.

## Resolution and controls

Compute M = (p<sub>00</sub> − p<sub>01</sub> − p<sub>10</sub> + p<sub>11</sub>)/4. The following table compares 10<sup>6</sup>M/ε<sup>2</sup> at fixed amplitude 0.01 with a separate weak-limit integral. The two limits differ. Refining a grid at fixed amplitude need not reach the zero-amplitude prediction exactly.

| Cells per unit | Width 1 | Width 0.75 | Width 0.5 |
|---|---:|---:|---:|
| 8 | 12.8602 | 12.8756 | 2.2864 |
| 12 | 10.0474 | 11.7961 | 2.9626 |
| 16 | 9.5629 | 11.5834 | 3.1268 |
| Direct quadratic, order 44 | 9.3354 | 11.4818 | 3.2154 |

The time step is at most 0.32/n on the basic grid. The initial relative Hamiltonian defect is 0.00159 at n = 16 and the receiver harmonic constraint ratio is below 0.00050. Neither number bounds the error on this tiny projection. Halving the maximum time step at n = 12 changes Q by at most 0.0232. Widening the domain or adding a coarser outer level at n = 8 changes it by less than 6 × 10<sup>−10</sup>. These outer checks share the same fine grid near the ports.

- Removing the adjustment gives + − − + at n = 12. Reversing its sign gives + − − − at n = 8. Removing one input eliminates dependence on that operand. In these controls the same solve supplies both rows with identical data.
- Adding 2 × 10<sup>−6</sup> to the left internal coefficient εη and subtracting it on the right gives − + − + at n = 8 at all widths. This changes a small component by its entire nominal size. It is one failed calibration, not a universal tolerance threshold.
- At n = 8, 12 the basic signs hold at all widths for amplitudes 0.001, 0.01, 0.1 and 1 at 1.97. On the n = 12 clock sweep all widths pass together at the six sampled times 1.95 through 2.00. At 1.935 and 2.04 some widths fail. Time stepping is restarted at each snapshot. These samples give no continuous timing guarantee.

The [raw table](../results/receiver.csv) contains 1,104 projections. Each distinct case and input row counts as one of 88 evolutions. The two timing cases each reuse four evolutions for 13 snapshots. The widths share one solution. These are deterministic parameter tests, so a success percentage across all rows would be misleading. Width changes here compress the test field on a single slice. The experiment does not shrink a complete new circuit in time.

## Do launch errors shrink?

The [24 additional solves](../results/perturb.csv) use the balanced controls with n = 12 and ε = 0.01 at width one. Scale the whole left packet, the whole right packet, or both, by 0.95 or 1.05. Each change includes the weak adjustment. Recompute the conformal metric for each amplitude setting. Normalize all readings at a port by the same clean 2M ≈ 2.00949 × 10<sup>−9</sup>, without refitting any perturbed data. This scaling is a diagnostic. It does not model a physical amplifier.

| Input | Packet scaled | Normalized reading at 0.95 | At 1.05 | Secant | Ideal slope |
|---|---|---:|---:|---:|---:|
| 01 | Left | −0.88953 | −1.03211 | −1.426 | −1.5 |
| 10 | Right | −0.88525 | −1.02711 | −1.419 | −1.5 |
| 11 | Both | 0.92434 | 1.02655 | 1.022 | 1 |
| 01 | Both | −0.86652 | −1.05880 | −1.923 | −2 |

The ideal prediction uses F(x, y) = (xy − x − y − (x<sup>2</sup> + y<sup>2</sup>)/2)/2. To scale the left packet on input 01 set x equal to the positive scale and y = −1. Then ∂<sub>x</sub>F = (y − 1 − x)/2 equals −1.5 at the clean input. All measured signs survive these changes. Some normalized changes are larger than the perturbation. The [secants](../results/perturb_summary.txt) are finite differences at one resolution. The proof of [scalar instability](WeakGate.md) is separate.

## Reproduction

Run from the repository root after installing the [CPU dependencies](Reproduction.md). The saved tables need only Python's standard library.

~~~bash
python3 tools/receiver_audit.py
python3 tools/perturb_audit.py
~~~

For a fresh numerical run, choose one build for the same double precision source. The CPU version may take considerable time. Use an empty directory and a compatible device for the optional CUDA build.

~~~bash
export SOLVER_DIR="$(mktemp -d)"
src=experiments/localized
g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fopenmp -fPIC -shared \
    "$src/harmonic.cu" -o "$SOLVER_DIR/harmonic.so"
# To use CUDA instead, replace the preceding compile command with
# nvcc -std=c++17 -O3 -arch=native -Xcompiler=-fPIC -shared "$src/harmonic.cu" -o "$SOLVER_DIR/harmonic.so"
export OMP_NUM_THREADS=2
bash tools/receiver_cases.sh "$SOLVER_DIR/run"
python3 tools/receiver_audit.py "$SOLVER_DIR/run/receiver.csv"
bash tools/perturb.sh "$SOLVER_DIR/gain"
python3 tools/perturb_audit.py "$SOLVER_DIR/gain/perturb.csv" "$SOLVER_DIR/run/receiver.csv"
~~~

The saved sweep used CUDA. The case named cpucheck is a small grid for comparing backends. To inspect an individual row set, run the command below with the same library.

~~~bash
python3 experiments/localized/receiver.py trial --n 12 --theta .00285 --eta -.00019665
~~~

See the [summary](../results/receiver_summary.txt) for all controls and the [scalar analysis](WeakGate.md) for what a second gate would require.
