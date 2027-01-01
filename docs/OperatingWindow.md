# Choosing one pump setting for every input

A pump setting has to work for all four rows, at both ports, and across the required perturbations. The [Lean checks](../formal/OperatingWindow.lean) establish the arithmetic below for rational data by clearing denominators. They assume the input intervals and uncertainty bounds are justified. No gravitational operating interval is established here.

## How much room is enough?

On a single continuous branch, give each case a usable interval [Lᵢ, Uᵢ). Allow an absolute endpoint uncertainty hᵢ by shrinking each side. Intersect the results.

    L = maxᵢ (Lᵢ + hᵢ)      U = minᵢ (Uᵢ − hᵢ)

With fractional pump uncertainty 0 ≤ ρ < 1, a positive nominal setting p can work precisely when its entire range lies inside that intersection.

    L / (1 − ρ) ≤ p < U / (1 + ρ)

For nonnegative L and positive U the interval exists exactly when (1 + ρ)L < (1 − ρ)U. At 1% uncertainty the usable width U − L must exceed 2% of the midpoint. Equality fails because the upper boundary is excluded.

**Choose p = (L + U)/2 to maximize the smaller absolute clearance.** As p increases, the lower clearance (1 − ρ)p − L grows and the upper clearance U − (1 + ρ)p shrinks. They meet at this setting, leaving clearance [(1 − ρ)U − (1 + ρ)L]/2 on each side. For example, an illustrative interval [0.98, 1.02) and ±1% pump uncertainty give p = 1, possible amplitudes from 0.99 to 1.01, and 0.01 clearance on each side.

The [SDK](../gravity_computer/critical.py) computes nominal bounds with a common endpoint allowance. A dispersal interval alone covers only the dispersal test. Intersect separately justified restoration and history constraints before calling a setting usable. Never bridge an unresolved gap with this calculation.

## How much improvement is resolved?

For each port use the [fixed child projection](Diagnostics.md). Let q̂ be the measured alternating average of the four projected rows in launch units. Each measured row differs from its true projection by at most δ. If the largest true full waveform error is E, then

    |q̂ − 1/2| ≤ E + δ.

Each signed term contributes at most E + δ before averaging. Alternating errors can all add, so averaging four rows gives no worst-case reduction. Reject a tolerance τ if |q̂ − 1/2| > τ + δ. Passing this test still requires checking every full waveform.

For matched pump-on and pump-off measurements, choose the claim first. To certify a **signed increase** larger than m, require q̂_on − q̂_off > m + δ_on + δ_off. To certify **improved alignment**, apply the same strict margin to |q̂_off − 1/2| − |q̂_on − 1/2|. A signed increase from 0.49 to 0.54 moves farther from the target. A separate decrease in maximum waveform error needs uncertainty bounds for that score. Grid spread can guide follow-up runs, but it need not bound the error to the continuum solution.
