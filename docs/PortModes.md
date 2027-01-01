# How much information reaches the two gravitational receivers?

**The measured fields retain distinguishable input information.** They fail the full child-waveform requirement. Joint linear sensing followed by an external optical gate succeeds on the archived rows. Removing the entire two-data interaction from those readings preserves success. This control locates the useful logic in the external gate.

A [joint bound and independent replay](PairVerdict.md) check whether combining both ports can rescue the measured channel.

[Measured modes](../results/port_modes.json) · [Audit](../results/wave_audit.txt) · [Receiver theorem](Separation.md) · [Four-sign protocol](Delayed.md) · [Optical switch](Parametric.md)

## One port and one time

Take the tensor K at t = 1.97 throughout the radius-0.5 ball at each of y = −1.5 and +1.5. Use the Frobenius norm at all cells in the common Cartesian frame and divide by the norm of the desired unit child including its amplitude ε. The [launch](Delayed.md) holds each pair of pump phases fixed across the four data words. Normalize each configuration using its own template. Count 28 pumped settings plus three pump-off settings, each at both ports.

For signs a,b write the measured vector as X = C + aA + bB + abM. The [extraction program](../experiments/localized/port_modes.py) subtracts fields before forming inner products to avoid loss of precision when C is large. It retains the Gram matrix of A,B,M and direct distances to X₁₁. The [audit](../tools/wave_audit.py) converts the contrast Gram to a centered row Gram using exact rational arithmetic on stored floating-point entries, checks direct distances and compares the mixed norms with a separate analysis.

| Quantity over 62 individual ports | Range |
|---|---:|
| Critical additive error radius d/2 | 0.030703 to 0.031335 |
| Minimum Lipschitz gain at radius 0.01 | 43.87 to 45.21 |
| Upper bound on affine noise radius | 8.67 × 10⁻⁸ to 1.784 × 10⁻⁷ |
| Necessary second-derivative norm at radius 0.01 | 123.72 to 126.69 |

Here d is the smallest distance between fields requiring opposite output signs. The exact separation condition is d > 2r. Thus **every deterministic single-port rule fails at radius 0.032** on these samples. Radius 0.01 permits a mathematical decoder but excludes an affine rule under the [robust requirement](Separation.md). The 0.064 tolerance is the allowed *output* error. The radius r specifies independent hostile *measurement* errors, in fresh-child units. No empirical claim about the actual noise or continuum field follows from this hypothetical budget. A time trace, a second port or an additional observable changes the input space.

## Two opposite answers under refinement

We chose the two words 1110 and 0110 in data-then-pump order. They require opposite NAND outputs at both ports. Use the full harmonic solver at fixed D = 1.25, p = 3 and ε = 0.01, uniform spacings 1/n, the same initial pulse geometry and clock as the four-sign study. The two signs share the initial metric. Check finite fields and the spatial and time signature margins at each checkpoint. The finest evolution used 240 × 360 × 240 cells. It reaches the proposed resolution from the [exact linear calibration](Delayed.md#is-the-central-pulse-resolved).

| n | Pair distance −y | Pair distance +y | Pump H | Center H | Center M | Worst full error |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 0.060810 | 0.060845 | 0.04893 | 0.02160 | 0.01559 | 40.940 |
| 32 | 0.061221 | 0.061264 | 0.01837 | 0.01223 | 0.00693 | 40.958 |
| 40 | 0.061046 | 0.061086 | 0.00811 | 0.00644 | 0.00304 | 40.862 |

H and M are [normalized spatial constraints](EquationsAudit.md) on word 1110 in radius-3/8 balls at the positive pump initially and the origin at t = 1.25. At n = 40 the positive receiver at the final time has H and M ratios of 0.00195 and 0.00102 in a radius-0.5 ball. The output errors concern the complete K tensors, in units of their fresh templates. A closed-ball radius of 0.032 already suffices for overlap on the selected opposite pair. These finite measurements supply no rigorous bounds on continuum waveforms. Constraint errors are separate diagnostics.

Because the two launched data words alone can reject the robust interface, this run spends resolution on a pair. It cannot estimate the two-data mixed term, establish a collapse threshold or prove regular dispersal. Those tests require more words, controlled boundaries and independent evolution or slicing.

The constraint ratios in the table decrease with refinement. The two pair distances rise at 32 and then fall at 40. We have no basis for a monotone extrapolation of either distance.

### Could subtraction or a better grid change the verdict?

Even with perfect measurements, a fixed common subtraction, rotation or other map that never increases distances cannot restore the two fields. The targets are distance 2 apart. If both errors are at most e, the triangle inequality requires 2 ≤ 2e + d. On the finest grid d < 0.0611 at each port, so **at least one error exceeds 96.9%**. This statement uses the full tensor distance and makes no noise assumption.

Suppose the two exact fields could each be placed within η of their computed values in a common norm with identical template normalization. The exact pair distance is then at most d + 2η. Meeting the 6.4% tolerance with a distance-preserving or contracting map would require η > 0.9054. In contrast, to carry the 3.2% impossibility result for *arbitrary* decoders into the continuum by this argument, a sufficient bound would be η ≤ 0.00145. The runs provide no such error enclosure. This difference is why the direct waveform result is stronger evidence than the noisy classification test.

## A different use for the two outputs

A rotation by π about z leaves both D pump polarizations and their centers invariant, for any pump signs. It exchanges the ports. Let J = diag(−1,−1,1). In local receiver coordinates r form

    U(r) = [K₋(r) − J K₊(J r) Jᵀ] / (2 ε).

The pure pump response cancels by symmetry under an invariant boundary and sampling rule. Effects involving the data can remain. A joint instrument needs both fields, a relative orientation, a known amplitude scale and a common clock. It is outside the single-port problem above.

Use the ten monomials of degree at most two at ξ = 2r with radial weight (1 − |ξ|²)³. Sum against the nine components of U, including the cell volume n⁻³, to obtain a vector f of length 90. Calibrate with only the four pump-off words at n = 16. Put their two single-sign contrast rows in Q. Use the same filters (QQᵀ)⁻¹Q on every other vector. The rows of Q are independent on the calibration data.

Across the 120 remaining four-sign study rows the largest absolute error in either recovered amplitude was 0.052115. This is a deterministic validation across the sampled settings. The filters were designed using known geometry and calibration labels. The remaining rows come from related simulations and need not be statistically independent.

Feed both real estimates directly to the [three-stage gate](ExactSwitch.md), followed by two more independent gates on its children. Test the four choices of the two fresh operands for every row. All **480 forks** pass. The worst parent or child error is 0.00013011 or less.

Without refitting, the six higher-resolution rows gave a maximum amplitude error below 0.020. All 24 additional forks passed, with worst gate error below 0.000016. A pair alone cannot supply the four-word control below.

On the 120 rows, remove ab times the measured ab contrast using all four rows at each setting. This is an offline ablation, unavailable on a single unknown word. The filters are linear, so subtraction before or after filtering agrees. Again 480 of 480 pass with nearly the same maximum error. There is no evidence that the useful computation requires nonlinear gravitational mixing. In hardware, detecting the coordinate field and launching a coherent optical mode would itself require an unimplemented physical interface.

## Reproduce

To check the archived data run `python3 tools/wave_audit.py` with NumPy. To regenerate from fields, follow the [raw four-sign replay](Delayed.md#reproduce) through creation of the raw directory and retain the compiled kernel. Use a fresh destination, a compatible accelerator with ample memory or the slower CPU backend, and run

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
for n in 24 40 32; do
    python3 experiments/localized/refine_pair.py "$SOLVER_DIR/pairs/n$n" "$n" 1110 0110
done
python3 experiments/localized/port_modes.py "$SOLVER_DIR/raw" "$SOLVER_DIR/pairs" > "$SOLVER_DIR/modes.json"
python3 tools/wave_audit.py "$SOLVER_DIR/modes.json"
~~~

The [refinement code](../experiments/localized/refine_pair.py) saves the tensor samples and the geometric diagnostics. The repository ships reduced records for all 90 sensor entries, contrast geometry and the two-word checks. The large raw fields are reproducible separately. Compare tolerances and physical observables when changing platform or discretization.
