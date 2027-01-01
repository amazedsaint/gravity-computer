# Can the two gravitational outputs rescue one another?

**A joint receiver still needs large gain.** On the finest sampled grid even a receiver using both complete tensors incurs a worst error above 96.945% if it cannot increase distances. Subtracting a common background alone gives a worst error above 100%. An independent reflection argument rules out a family of shape-tolerant gates irrespective of gain. These conclusions have different hypotheses.

[Measurements](../results/port_modes.json) · [Launch and units](PortModes.md) · [Independent check](../tools/check_pair_verdict.py) · [Lean statements](../formal/PairVerdict.lean)

## A sharp two-word guarantee

At time 1.97 take all components of the spatial tensor K in radius-0.5 balls at y = ±1.5. At each port divide fields by the Euclidean norm of the fresh child template including its amplitude. Fix the coordinates, clock and gain. Let X and Y be the normalized observations for words 1110 and 0110 respectively, in data then pump order. The target is +T on X and −T on Y, with T a unit vector. For a joint instrument write T for the pair of unit templates.

Use a single port or both. For the latter, use the root mean square of the two port norms at both input and output. Equivalently one can use the unscaled concatenated norm for both and rescale all distances by √2. Denote the input distance by d. A receiver F with gain bound G on this pair satisfies ‖F(X)−F(Y)‖ ≤ Gd. The largest single-child error e bounds both joint errors. The triangle inequality along +T, F(X), F(Y), −T gives

    2 ≤ 2e + Gd.

For G = 1 and d ≤ 2 this bound is sharp on the pair. The abstract readout F(Z) = (d/2 − ‖Z−X‖) T is nonexpansive by the reverse triangle inequality. It emits ±(d/2)T, attaining error 1 − d/2 on both words. This construction stores a prototype. It supplies no physical mechanism for emitting a template.

| Cells per unit | d at −y | d at +y | Best joint error at G = 1 | Best subtraction at −y | Best subtraction at +y |
|---:|---:|---:|---:|---:|---:|
| 24 | 0.060810381 | 0.060845281 | 0.969586083 | 1.000684195 | 1.000721678 |
| 32 | 0.061220729 | 0.061263698 | 0.969378891 | 1.000688405 | 1.000725042 |
| 40 | 0.061046140 | 0.061085908 | 0.969466986 | 1.000685182 | 1.000721502 |

At 40 cells per unit each port distance is below 0.0611. The joint distance is also below 0.0611. To reach e ≤ 0.064 the measured joint pair needs **G > 30.65**. This bound concerns the two measured words. A four-word affine receiver faces the separate mixed-contrast requirement in [Separation](Separation.md).

To assess sensitivity to discretization, suppose each exact field in the same normalized metric were within η of its numerical value. Replace d by d + 2η above. Reaching e ≤ 0.064 with G = 1 would require η > 0.90545. No continuum error enclosure is supplied. Energy conservation by itself does not imply G ≤ 1. Two fields of the same energy can become easier to distinguish.

## What if only the background is wrong?

At one port allow any fixed tensor C to be subtracted. The errors are distances from C to the two residuals X−T and Y+T. No ball enclosing them has radius less than half their separation. Their midpoint C = (X+Y)/2 attains that radius. Write p = ⟨X,T⟩ and q = ⟨Y,T⟩. The optimal worst error r thus satisfies

    r² = ‖X−Y−2T‖²/4 = 1 + d²/4 − (p−q).

Every refined port has p < q. The residual difference points partly against the required sign, so even the optimal subtraction gives r > 1. A further rotation or phase flip changes this test. The preceding nonexpansive bound still applies if the same isometry is used for both words.

## Can arbitrary nonlinear gain overcome observation error?

Allow separate worst-case additive errors at each port up to radius 0.032 in fresh-template units. On both ports the midpoint of X and Y is then admissible on either word. A joint decoder receiving these two midpoints has the same input twice. Its worst error is at least 1 regardless of its power supply.

The same test works on 31 complete four-word tables. For X(a,b) = C + aA + bB + abM, with bit zero encoded by sign +1, differences of 00, 01 and 10 from 11 are 2(A+B), 2(A−M) and 2(B−M). Their squared norms follow from the stored Gram matrices. In each table **the same pair 01 and 11 is closest at both ports**. Consequently the sharp critical radius for independent errors per port is half the larger of those two port distances. Below this value the opposite-label sets are disjoint and can be classified by a stored-prototype rule. The 31 radii span 0.0307198640 to 0.0313348524.

This 3.2% hypothetical error model permits a different perturbation for each word and port. It describes neither observed noise nor a shared constant bias. The [external optical calculation](PortModes.md) uses the noiseless readings. A joint measurement of extra times or channels would require its own test.

## A reflection obstruction preserving free input norms

The following argument concerns a separate pair of words and does not rely on numerical evolution. Let D, R and Z be the three equal-norm orthogonal seed tensors from [the reflection construction](VacuumLimits.md). Reflection S through z = 0 acts with signs −, + and − respectively. For θ = 0.00285 and k = −0.0000019665 write the nominal data as

    L = cos(θ) D + sin(θ) R + k Z
    B = −sin(θ) D + cos(θ) R + k Z.

Replace these by √(1+k²) D and √(1+k²) R. Both retain their individual free L² norms. In each case the relative change is

    √(2 − 2 cos(θ)/√(1+k²)) < 0.0028499997140.

This preserves the norms of the free conformal tensors. The physical metric must be solved again and the mass may change relative to the nominal geometry. The two pump signs are opposite. Reflection exchanges and negates the pumps, fixing their joint launch. It flips the left data sign only. Because the supports are disjoint, the scalar constraint source is invariant. Assume a unique positive conformal solution, a regular development and reflection-equivariant boundaries, frames and output registration. The full outputs are then related by the reflection.

With right bit zero, either left bit requires −T. If the output is U on the first word and SU on the other, reflection isometry gives

    2e ≥ ‖T−ST‖,      e ≥ √(1−sin²(θ)/(1+k²)) > 0.9999959387527

for the nominal translated left template. This remains true with joint processing respecting that action. The result applies if the input specification admits these shape changes. Fixed polarization with amplitude errors only, or an external orientation reference that breaks the reflection, need separate analysis.

## Independent checks

Run from the repository root with Python assertions enabled.

~~~bash
python3 tools/check_pair_verdict.py
lean formal/PairVerdict.lean
~~~

The checker uses fractions for comparisons on the recorded decimal fields. It also expands each seed as a rational polynomial times (1−|x|²)⁷ inside the unit ball. It verifies the trace, divergence and reflection parity coefficient by coefficient. For the continuum inner products it integrates each remaining monomial against (1−|x|²)¹⁴. Odd powers vanish. Substitution of squared coordinates in the eight octants gives the moment for powers 2a, 2b, 2c,

    Γ(15) Γ(a+½) Γ(b+½) Γ(c+½) / Γ(a+b+c+33/2).

Dividing out π leaves a rational number. The alternating sine series through degrees five and seven brackets the shape and odd-fraction calculations after squaring. Lean proves the metric and algebraic implications under their stated hypotheses. It does not verify the Python code, Cauchy evolution or physical field measurements.

For a second extraction from the six tensor files, follow [the refinement instructions](PortModes.md#reproduce) and run

~~~bash
python3 tools/check_pair_verdict.py --raw "$SOLVER_DIR/pairs"
~~~

This recomputes the templates on half-cell coordinates from the expanded polynomials, using NumPy long doubles. It compares the six distances, twelve projections and twelve full errors to the archived values. The largest absolute discrepancy across the 30 readings was 3.31 × 10⁻¹³. The comparison tolerance targets the recorded data on the same discretization. It gives no bound on differences between distinct solvers.
