# Which wires fail in a four-bit optical adder?

**For order 64, all 256 ordered input pairs give five acceptable final fields, but only 248 pass at every gate.** The eight exceptions are the ordered pairs of odd operands adding to 16. Each fails only at gate 78. A coarse sampling of the pulse can hide the failure. Order 96 passes both tests in the same ideal propagation model, at increased input bandwidth.

A [separate interval proof](AdderCheck.md) certifies the gate-78 failure on all eight highlighted pairs. The counts of passing wires and the crossing between orders 66 and 67 are numerical results.

[Independent calculation](../experiments/parametric/edges.py) · [Convergence tables](../results/edges.txt) · [Pulse equations](Pulses.md) · [Three-stage gate](ExactSwitch.md) · [Circuit routing](../gravity_computer/parametric.py)

## What is being tested?

Each use of the [three-stage switch](ExactSwitch.md) receives incoming fields, a fresh reference T and fresh harmonic supplies proportional to T. A balanced splitter emits two identical signal waveforms. Retarded time t is measured in units of the field's 1/e half-width. The common pulse has unit peak and shape

    Tₘ(t) = exp(−|t|ᵐ).

The logical sign Y is +1 for zero and −1 for one. External operands and auxiliary logic inputs launch as ±Tₘ. Inside the adder the entire emitted signal feeds the next gate. The reference and pumps share the original clock, with no adjustment to match the arriving field.

We use the 84-gate ripple circuit with four data bits per operand and a final carry. Each of the four bit positions uses 21 gates. The **final** test examines the four sum fields and carry. The **all-wire** test examines each gate's emitted waveform, including intermediate fields. Identical splitter outputs need only one score. Both tests require the following relative error to be at most 0.064 on each assessed wire.

    E = ‖S − Y Tₘ‖₂ / ‖Tₘ‖₂

A separate sign test measures Y⟨S,Tₘ⟩/‖Tₘ‖₂². No logical decisions enter the propagated signal. A parallel truth calculation labels the outputs for scoring and checks each sum against ordinary integer addition.

Here the propagation has zero walk-off, dispersion, loss and phase mismatch. Retarded times evolve independently. The following change of variables relies on this idealization. The [finite-propagation experiments](Pulses.md) test additional effects separately.

## Sampling changes the answer

At m = 64 we first sample the interval from −2 to 2 on a uniform grid, then independently shift the integration nodes by half a grid step. The pulses and the clock stay fixed.

| Time samples | Grid | Pairs passing all wires | Largest wire error | Largest final error |
|---:|---|---:|---:|---:|
| 1,024 | Aligned | 256 | 0.063201 | 0.049647 |
| 1,024 | Half-step | 248 | 0.067110 | 0.054476 |
| 2,048 | Aligned | 248 | 0.065185 | 0.052118 |
| 4,096 | Aligned | 248 | 0.065363 | 0.052447 |
| 8,192 | Aligned | 248 | 0.065357 | 0.052434 |
| 16,384 | Aligned | 248 | 0.065357 | 0.052434 |

The affected inputs are (1,15), (3,13), (5,11), (7,9) and their reversals. Gate numbers start at one in execution order. Gate 78 is the first NAND combining the two split operands of the second XOR in the most significant bit. Its largest relative error is **0.06535703**, about 0.00136 above tolerance. The largest error among passing wires is 0.06159605. The minimum signed projection remains about 0.99676.

The error is concentrated in the edges. About **95.23% of the squared error** at the failing wire comes from 0.99 < |t| < 1.01. Near |t| = 0.99824, the target is +0.40938 and the field is −0.30224. The local sign has reversed even though the integrated sign is strong. This also explains why a final sum can pass a waveform test that fails inside the circuit.

## Independent integration near the edges

For a fixed wire and word, denote its signed response by F(p) when the common instantaneous pulse value is p. All incident data, fresh references and fresh pump amplitudes depend on that same p. The exact memoryless transfer is independent of m at fixed p. Retain the desired sign Y separately. Let

    q = log(|t|ᵐ)        p(q) = exp(−exp(q))
    Δ(q) = Y F(p(q)) − p(q)
    Dₘ = ∫₀^∞ Tₘ² dt = 2^(−1/m) Γ(1+1/m).

Evenness cancels the factor of two in the normalized error. Since |t| = exp(q/m), the exact integral is

    Eₘ² = ∫ Δ(q)² exp(q/m) dq / (m Dₘ).

We also evaluate the signed projection as 1 + ∫ Δ(q) p(q) exp(q/m) dq / (m Dₘ). This avoids integrating the constant plateau numerically. The denominator follows by the substitution 2tᵐ into the gamma integral.

The [calculation](../experiments/parametric/edges.py) uses three checks.

1. The uniform time grids above use the real hyperbolic solution for each stage.
2. A direct calculation on the positive half of the original time window uses Gauss–Legendre quadrature on 38 fixed panels, including 32 equal panels from 0.875 to 1.125. We compare 32 and 96 nodes per panel.
3. Composite midpoint quadrature on −30 ≤ q ≤ 4 uses 512 through 8,192 nodes. It evaluates the real stage by the rational form 2Ru/(1+u²) with R = √(s²+b²) and u = s exp(RL)/(R+b), including the sign of s. A zero input and zero pump give zero directly. We also extend the range to [−40,5].

The time calculations solve for the middle-stage parameters by Newton iteration in asinh(λ). The logarithmic calculation uses the SDK's bisection in λ. The calculations share the circuit topology and the ideal differential equations. They reuse 944 distinct symmetric input-expression pairs across the 256 rows. Reuse means evaluating identical expressions once, preserving every output waveform at the requested nodes. Two different waveforms encoding the same bit remain distinct.

Across all five tabulated orders, the 96-node-per-panel calculation and the 4,096-point logarithmic calculation differ by less than 3.2 × 10⁻¹² in any individual relative error. Extending the log window at 4,096 nodes changes those errors by less than 1.4 × 10⁻¹³. These are empirical convergence checks. They provide no rigorous quadrature enclosure.

## Steeper edges have a bandwidth cost

| Order m | All wires pass | Final outputs pass | Worst wire error | Worst final error | RMS angular bandwidth |
|---:|---:|---:|---:|---:|---:|
| 64 | 248/256 | 256/256 | 0.065357 | 0.052434 | 4.0482 |
| 66 | 248/256 | 256/256 | 0.064339 | 0.051617 | 4.1095 |
| 67 | 256/256 | 256/256 | 0.063848 | 0.051223 | 4.1398 |
| 96 | 256/256 | 256/256 | 0.053180 | 0.042668 | 4.9383 |
| 128 | 256/256 | 256/256 | 0.045976 | 0.036889 | 5.6909 |

Solving numerically for a worst error of 0.064 between m = 66 and 67 locates a crossing near **66.68736**. This is a local estimate for this particular finite circuit, frame and tolerance. We have no global monotonicity claim.

### Why the error falls

For any fixed finite circuit of the exact nominal gates, F(1) = Y by induction and F(0) = 0. The finite-time flow of the polynomial stage equations depends smoothly on initial fields. Conserved total power bounds each stage on the compact input range. Thus Δ(q) is O(exp(q)) as q tends to −∞ and O(exp(−exp(q))) as q tends to +∞. For m ≥ 1 the weight exp(q/m) is bounded by 1 on the negative half-line and exp(q) on the positive half-line. Dominated convergence gives

    m Eₘ² → C = ∫ Δ(q)² dq.

A maximum over finitely many wires and input words commutes with this limit. The estimate for √(max C) here is 0.51744. In contrast, the supremum of the absolute distortion is independent of m because every pulse sweeps out the same amplitudes. The distorted region narrows in time. This mechanism requires an exact nominal plateau and applies at fixed circuit size.

For a real even envelope, Parseval's identity gives its squared RMS angular bandwidth as the ratio of the squared norms of its derivative and the field itself. Differentiating Tₘ and integrating gives

    σ² = ‖Tₘ′‖₂² / ‖Tₘ‖₂²
       = m 2^(2/m − 2) Γ(2 − 1/m) / Γ(1 + 1/m).

Thus σ grows as √m/2 while Eₘ decays as √C/√m when C is positive. Their product tends to √C/2 in these normalized units. Sharpening a pulse therefore requires more bandwidth even in the ideal model. The estimates say nothing about whether finite-bandwidth hardware can retain the same signal quality. A physical test must include the change in dispersion and delay sensitivity as the edges steepen.

## Reproduce

From the repository root with NumPy and SciPy installed, run

~~~bash
python3 experiments/parametric/edges.py
~~~

The [recorded output](../results/edges.txt) lists both scoring rules and the grid comparisons. The [direct arithmetic simulation](../experiments/parametric/arithmetic.py) additionally tests nonideal propagation. Its finite-step results cannot be replaced by the memoryless quadrature.
