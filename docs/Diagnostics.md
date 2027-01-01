# Does the mixed signal point toward the child waveform?

The [pump archive](../results/pump.json) contains 18 four-row configurations and three isolated-pump controls. Testing both recorded receiver widths gives **36 two-port comparisons**. None pass either test below. This reanalysis uses the stored child projections and tensor errors. It adds no gravitational evolutions.

~~~bash
python3 -m examples.screen
~~~

## A necessary condition for approximate restoration

Take the four received vectors X in order 00, 01, 10, 11. Freeze the child template T, receiver clock, basis, width and sampling weights before testing. The signed NAND targets are Y εT with Y = (−1, −1, −1, +1) and nominal launch amplitude ε. Define the projected amplitude P, normalized mixed coefficient q, and full error E by

    Pᵢ = ⟨Xᵢ,T⟩ / ‖T‖²
    q  = (P₀₀ − P₀₁ − P₁₀ + P₁₁) / (4ε)
    Eᵢ = ‖Xᵢ − Yᵢ εT‖ / (ε ‖T‖).

An ideal gate has q = 1/2. By Cauchy–Schwarz, each projected residual has magnitude at most Eᵢ in launch units. Averaging the four signed residuals gives

    |q − 1/2| ≤ (E₀₀ + E₀₁ + E₁₀ + E₁₁) / 4 ≤ max Eᵢ.

The bound is sharp when residuals have the same magnitude and alternate along T with signs (+, −, −, +). This test allows unequal errors across the three negative rows. The [optimized affine measurement](Pump.md) addresses a different question with exactly equal negative levels and an adjustable readout. Its reference norm differs from the child norm.

The SDK uses τ = 0.064 as an engineering benchmark drawn from the reversible model's amplitude bound. No theorem transfers that bound to a gravitational tensor. Each port needs **0.436 ≤ q ≤ 0.564**. Across all 72 archived port readings, q ranges from roughly −4.23 × 10⁻⁸ to +1.78 × 10⁻⁸. Numerical uncertainty limits interpretation of the small signs and differences. The sampled values fall far outside the target interval.

## Full sample test

A common offset cancels from q. A history signal perpendicular to T can also pass the directional test. Require Eᵢ ≤ τ for every row at **both** ports, without fitting offsets, signs, delays or amplitude factors. The archive records errors across a spatial sample of extrinsic curvature K at one time. It cannot establish waveform fidelity over time, a complete Cauchy state, horizon avoidance, radiated history or successful reuse.

For new measurements, flatten each row in the same physical frame and time window. Multiply data and template by the square roots of any quadrature weights. Each port supplies four real vectors of the same length as T. The synthetic example has an orthogonal error in a single row at the second port.

~~~python
from gravity_computer.diagnostics import screen_waveforms

clean = [(-1, 0)] * 3 + [(1, 0)]
leak = [(-1, 0.08)] + clean[1:]
report = screen_waveforms((clean, leak), template=(1, 0), epsilon=1)
assert report.passes_direction
assert report.worst_error == 0.08
assert not report.passes_waveform
~~~

Use `screen_summaries(((P_left, E_left), (P_right, E_right)), epsilon)` for precomputed statistics in the same normalization. It checks the consistency of projected and full errors, then relies on the supplied norms. Both APIs use floating-point arithmetic. Quantify discretization and extraction errors separately before interpreting a near-boundary result.
