# Null rays from the two launch supports

Can either data pulse influence the central sphere before the expansion measurement? The [ray tracker](../experiments/localized/rays.py) follows a finite sample of future null normals in the supplied evolving metric. A crossing indicates a possible causal path in that numerical geometry. A missing crossing leaves earlier arrivals by other paths open.

## Reproduce the checks

From the repository root, run

```bash
python3 experiments/localized/check_rays.py
```

The [analytic checks](../experiments/localized/check_rays.py) include flat space, a constant shift, a time-dependent spatial scale, transverse bending in Rindler coordinates, a ray leaving the grid and an invalid slice. In flat space the central rays first reach coordinate radius 0.375 at time 0.125. With shift 0.25 along the positive x axis the coordinate speeds toward the target are 0.75 from the left and 1.25 from the right. The corresponding times are 1/6 and 1/10.

## Input and launch geometry

Call `track(states, h, times)` with equally shaped, cell-centered cubes of the ten covariant metric perturbations in [evolution.py](../experiments/localized/evolution.py) order. Each array has shape `(10,m,m,m)`. The origin lies at index (m−1)/2 in each coordinate. Use independent copies when saving mutable solver states. Times must start at zero and strictly increase. All distances and times reported here use the evolution coordinates.

For each unit support centered at x = ±1.5, choose the nearest tip to the origin and two rings of eight equally spaced azimuths at transverse radii 3/32 and 3/16 on the facing cap. The initial spatial covector is the displacement from that support's center to its boundary, normal to the unit sphere. Choose the future null root directed outward from the data support. These are limiting fronts. The smooth data seeds themselves vanish at their support boundaries.

## Equations and numerical controls

Write γ for the spatial metric, β for the contravariant shift, α for the lapse and p for the spatial covector. Set E² = pᵀ γ⁻¹ p and v = (1, dx/dt). With spacetime indices a,b summed, the null Hamilton equations in coordinate time give

    pᵗ    = E / α
    dx/dt = γ⁻¹ p / pᵗ − β
    dpᵢ/dt = (pᵗ / 2) (∂ᵢ g[a,b]) v[a] v[b]

The code interpolates the metric linearly between snapshots and uses a tensor product of cubic Hermite polynomials with centered nodal slopes in space. Spatial derivatives come from those same polynomials. The time dependence enters through the metric at each Runge–Kutta stage. Every fourth-order step stays in a single snapshot interval and has duration at most h/4. Stage speeds corresponding to a drift above half a cell per component reject the integration.

The code rejects nonpositive spatial eigenvalues, nonpositive squared lapse, invalid momentum and relative null residual above 10⁻¹⁰ at any evaluated stage. The reported `max_null_error` is the maximum of the absolute contraction |g[a,b] v[a] v[b]| divided by the sum of the absolute contributions to that contraction. Since the tangent uses the null root, this checks algebra and conditioning. Path accuracy requires separate spatial, snapshot-time and integration-step refinement.

On each accepted straight chord between numerical positions the code finds the minimum distance to the origin and the first intersection with the target sphere. Grazing events can be sensitive to this approximation. If any stage or endpoint leaves the four-point stencil domain, tracking stops at that ray's last accepted state. No extrapolation is used.

- `min_radius` is the smallest radius among accepted paths on one side, including partial paths.
- `first_hit` is their earliest recorded crossing time or JSON `null`. The search includes every ray until its own stopping time.
- `hits` counts rays with a recorded crossing. A ray can cross before it exits.
- `completed` counts rays reaching `t_end`. The remaining rays are `exited`.

The two launch surfaces and the extraction sphere depend on the coordinates. No conclusion about fastest arrival, information transfer, trapped surfaces or collapse follows from this bundle alone.
