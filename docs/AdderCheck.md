# Independent checks of the optical adder

**An internal failure can be proved for eight input pairs.** In the ideal time-local three-stage model with the order-64 profile, gate 78 has relative waveform error at least **0.064266613** on each ordered pair of odd four-bit numbers adding to 16. The tolerance is 0.064. The proof bounds just a short part of the pulse. No assumption about unresolved contributions elsewhere is needed.

**With the specified mild propagation terms, a separate simulation passes all 256 additions on every wire.** It gives a worst error of 0.0436097120. This is a numerical test of a different propagation model. No hardware or continuum precision follows from this comparison.

[Integer certificate](../experiments/parametric/certify_edge.py) · [Bound record](../results/edge_certificate.txt) · [Independent simulation](../experiments/parametric/independent_adder.py) · [Simulation record](../results/independent_adder.txt) · [Pulse model](Pulses.md) · [Adder](WaveArithmetic.md)

## Which gate and which target?

The verification program specifies a static circuit independently of the SDK routing code. For each bit, gates 1–10 form an XOR of x and y. Gates 11–20 form an XOR of that result with the incoming carry. Gate 21 is the NAND of outputs 5 and 15, the inverted partial carries. Two successive inversions duplicate each operand using a fresh logical one at each inversion. The program checks the use of at most two child ports per gate, one use per external operand, twelve fresh logical ones per bit, gate order, XOR results and carries against integer addition.

The positive waveform T denotes a zero and −T denotes a one. A balanced splitter produces two identical fields. With common pumps and identical sections, exchanging a gate's operands leaves its field unchanged. Thus two identical unordered expression trees can be evaluated once, even across different inputs. The static circuit yields 944 distinct gate expressions over all 256 ordered pairs. Physical sources and gates are still counted individually.

At bit four, gate 78 is gate 15 in that bit's local numbering. The program checks the four pairs (1,15), (3,13), (5,11), (7,9) and their reversals. All eight have the same expression at gate 78 and the same target +T. The expression depends on 32 distinct gate evaluations including itself. These identities involve integer indices and truth labels alone.

## Proof of an internal waveform error

Use the [exact three-section design](ExactSwitch.md), with zero dispersion, loss, relative delay and mismatch. All references, data and incident harmonics have profile T(t) = exp(−t⁶⁴), including the harmonic scale factors. Interconnects preserve the fields and the clock. Each time slice evolves independently. For signal a and pump B, both real, the section equations are s′ = sb and b′ = −s². Since s²+b² is constant at a²+B², direct substitution gives the following output at length L.

    u = |a|L       v = BL       w = u²+v²
    g(w) = sinh(√w)/√w, with g(0) = 1
    D(u,v) = cosh(√w) − v g(w)
    s(L) = sign(a) u / (L D(u,v))

### Bounding the section over a time bin

On the time interval used below the certificate checks 0 ≤ v < 1 and 0 ≤ w ≤ 4. The denominator has the positive series

    D(u,v) = Σⱼ≥₀ (2j+1−v) wʲ/(2j+1)!.

Define J(w) = (cosh(√w) − g(w))/w, extended to J(0) = 1/3. The coefficient of wʲ in J is that in g divided by 2j+3, so 0 ≤ J ≤ g/3. Differentiating gives

    Dᵤ = u(g − vJ) ≥ 0
    Dᵥ = (v−1)g − v²J ≤ 0.

Consequently u/D increases with v. At fixed v, the derivative in u has sign M = D − uDᵤ. Since D is a series in u² with nonnegative coefficients, Dᵤᵤ ≥ 0, hence Mᵤ = −uDᵤᵤ ≤ 0. The function u/D can increase then decrease and has its minimum at an endpoint of any closed u interval.

For u in [x,y] and v in [v₀,v₁], bound the minimum at x and y with v = v₀. For the maximum use v = v₁ and the inequalities

    D − u²g ≤ M ≤ D − u²g(1 − v/3).

A nonnegative lower bound at y places a maximum at y. A nonpositive upper bound at x places one at x. If neither test decides the sign, y/D(x,v₁) is always an upper bound. Split intervals crossing a = 0 by odd symmetry. Finally divide by the positive interval for L. Treating u, v and L as independent enlarges the enclosure.

### Exact arithmetic and setpoints

All interval endpoints are integer multiples of 10⁻¹⁵. Division rounds outwards. Integer square roots bracket the irrational factors. For w ≤ 4, truncating both series for cosh(√w) and g(w) after w¹¹ costs at most 2·4¹²/24! < 10⁻¹⁵. For x in [0,5], truncating exp(x) after degree 48 costs at most 2·5⁴⁹/49! < 10⁻¹⁵. Both bounds sum a decreasing tail whose successive ratios are below 1/2. The program uses the upper endpoint for the upper partial sum and adds one unit for the tail.

To enclose the stationary root λ, compare exp((1−λ²)√(1+λ²)/(2λ)) with λ + √(1+λ²). The signs at 0.619345951139540 and 0.619345951139560 are opposite. Uniqueness follows from the [strict decrease of the root equation](ExactSwitch.md). Check B₂ = λ√2/3 and L₂ = (1−λ²)/B₂, and bracket the first and last lengths by the increasing cosh on the positive axis. This includes the analytic setpoints. The bound applies to ideal real inputs, with no additional launch perturbations required to produce the failure.

### Lower sum and normalization

Divide [0.99,1.025] into 1,800 bins with endpoints rounded down to the fixed grid, including both exact endpoints of the full interval. T decreases there. Repeated squaring and a reciprocal exponential give its enclosure [p,q] from the bin endpoints. Supply [p,q] to each reference and the corresponding signed interval to each operand. Propagate the combiner, three sections and balanced splitter in circuit order. If the result at gate 78 lies in [x,y], the squared defect throughout the bin is at least max(0,p−y,x−q)². Multiplying by the actual bin widths and summing yields

    ∫ from 0.99 to 1.025 (S₇₈ − T)² dt ≥ 0.004080635205.

For 0 ≤ t ≤ 1, convexity places exp(−2t⁶⁴) below the chord 1 − (1−exp(−2))t⁶⁴. For t ≥ 1, use t⁶⁴ ≥ 1+64(t−1). Since exp(2) > 7,

    ∫ from 0 to ∞ T² dt < 1 − 6/455 + 1/896 < 0.988.

Evenness cancels the factor of two between the full-line numerator and denominator. Dropping the nonnegative contributions outside the selected bins proves

    ‖S₇₈ − T‖₂ / ‖T‖₂ ≥ 0.064266613 > 0.064.

This is an analytic argument with an integer interval calculation. The implementation is separate from the Lean proofs. The [numerical edge study](Edges.md) estimates 0.06535703 and locates the other wire scores. The lower sum certifies at least these eight failures. It does not certify success on the other pairs or on the five final wires.

## Independent test with propagation

For the order-64 pulse on [−H,H), the mild parameters (walk-off, dispersion, loss, mismatch) are (0.005, 0.0001, 0.02, 0.03). The stronger set is (0.01, 0.0002, 0.05, 0.05). For each Fourier frequency k = πj/H the [coupled equations](Pulses.md) give the diagonal rates

    Aₛ = −α/2 + i d k²/2
    Aᵦ = −α/2 + i(d k² − wk − μ).

Use N equally spaced midpoint nodes for the temporal products and retain |j| < N/3. A quadratic product has frequencies below 2N/3 in absolute value, so no frequency shifted by ±N can enter the retained band. Every stage of the integration uses this projection. The initial template is also projected. The error uses all retained complex Fourier coefficients with Parseval normalization.

Write Y for both fields and F(Y) for their projected quadratic interactions. For each distance step h apply classical fourth-order Runge–Kutta to V(z) = exp(−A(z−h/2))Y(z) over 0 ≤ z ≤ h. Its derivative is exp(−A(z−h/2))F(exp(A(z−h/2))V). This integrates linear propagation in the variation of constants formula throughout the step. The [split-step simulation](../experiments/parametric/pulses.py) separately alternates linear propagation and local mixing. Neither calculation fits gains or adjusts arrival times at internal wires.

For a single signal mode at k and a harmonic at 2k choose μ = 3dk² − 2wk. The harmonic linear phase is twice the signal phase. Remove both phases and the common field loss exp(−αz/2). The remaining real equations have effective length 2(1−exp(−αL/2))/α. Against this exact test, the maximum absolute mode error sum fell from 8.10 × 10⁻⁷ at 24 steps to 2.95 × 10⁻⁹ at 96 steps.

| Setting | Bits | Product nodes | H | Steps | All wires | Worst wire | Worst final |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mild | 4 | 768 | 2 | 16 | 256/256 | 0.0436097040 | 0.0388120678 |
| Mild | 4 | 1,536 | 2 | 16 | 256/256 | 0.0436097041 | 0.0388120678 |
| Mild | 4 | 1,536 | 2 | 32 | 256/256 | 0.0436097120 | 0.0388120736 |
| Mild | 4 | 1,536 | 4 | 16 | 256/256 | 0.0436097040 | 0.0388120678 |
| Stronger | 1 | 1,536 | 2 | 24 | 0/4 | 0.0704448575 | 0.0660583991 |

Over all 21,504 internal gate scores, doubling the number of distance steps at N = 1,536 and H = 2 changed any error by at most 1.81 × 10⁻⁸. Doubling the product samples from 768 at fixed H = 2 and 16 steps gave 7.29 × 10⁻¹¹. Doubling both H and N at the same spacing gave 3.19 × 10⁻¹². The largest discrepancy in the stage energy transmission relative to the incident energy was below 8 × 10⁻⁷. These are numerical comparisons of selected settings. They leave arbitrary circuit depth, timing errors and fabrication tolerance unresolved.

## Reproduction

Run from a checkout with NumPy and SciPy. Keep Python assertions enabled.

~~~bash
python3 experiments/parametric/certify_edge.py
python3 experiments/parametric/independent_adder.py
python3 experiments/parametric/independent_adder.py --full
~~~

The short propagation run checks the four-bit wiring, exact plane-wave solution and one-bit examples. The full run also evaluates each four-bit pair at four resolutions or windows.
