# How level must the wheel be?

Take a wheel with eight tips, each 10 cm from the hub. Transfer one milligram from a heavy tip to the heavy tip opposite. The scale reads the same weight. A spin test gives the same moment of inertia. But the wheel now has a heavy side. If its axis leans even a little, the heavy side will try to roll downhill.

A neighbor supplies about 97.23 pN m of torque. With a tilt of 60 microradians, the milligram can supply **117.68 pN m** from the weight of the wheel itself. In a simulation that is enough to spoil 36 of 80 writes. Restoring balance at the same tilt restores all 80.

[Level the apparatus](../examples/leveling.html) · [Calculate the margin](../SDK.md#level-a-row-of-wheels) · [Trial records](../results/leveling.txt)

## Separate two kinds of gravity

~~~text
                       local axis
                           /        vertical
               −1 mg     /            |
                   o────●             |
                         ────o +1 mg  |
                             ↓        ↓
                        extra weight
~~~

The diagram exaggerates the lean. A spherical reference sits on the axis. Since its weight produces no turning moment about that axis, subtracting its reading leaves the wheel's imbalance intact.

Write a for radius, m for transferred mass and t for the angle by which the axis leans. At neutral put the overweight tip along +y. Use the positive wheel direction from +y toward +x and rotate the whole station around y so +x slopes down. The change in gravitational potential is −2amg sin(t) sin(w) at wheel angle w. The resulting torque is

    τ = 2amg sin(t) cos(w).

For any tilt direction the magnitude is at most 2amg |t|. Here g = 9.80665 m/s² is uniform standard gravity. Use the surveyed local field and vertical for a real design. The changing gravitational attraction between wheels is a different term. In the control that removes it, Earth still pulls downward.

## A sufficient tolerance for the entire fork

Use the [seven-station mount equations](Mounts.md) with the coaxial ballast. The pin centers are fixed during each run. Each cluster of wheel, reference, support shell and ballast may be installed with a different center error of Euclidean norm at most u and a rigid rotation of **total angle** at most t. This includes yaw after settling. The wire, motor, detector and link coordinates are calibrated locally. Assume the same scalar springs, damping and equilibrium noise. Any change in reaction law needs a separate allowance.

The argument works at every wheel angle. A target tip moves by at most u+at. A source whose distance to its pin is b moves by at most u+bt. Thus the relative displacement is bounded by δ=2u+(a+b)t. For a nominal separation lower bound d, every point of the straight interpolation stays at distance at least D=d−δ.

The derivative of the inverse-square force vector, with constants removed, is (I−3nnᵀ)/distance³ along unit separation n. Its biggest absolute eigenvalue is 2/distance³. The rotating tip's unit tangent also changes by at most t. For a source group of mass M kg the torque error from installation alone is therefore at most

    66.743 a (2 M) [t/D² + 2δ/D³] pN m.

Lengths are in metres and 2 kg is the target tip mass summed over the wheel. For mass transfer, keep the perturbed geometry fixed. The sum of the absolute tip mass changes at a station is 2m. Expand the change of a product using one unchanged and one updated factor in the two terms. The additional cost in pN m is at most

    66.743 a [2m M + 4m × (source is a wheel)] / D².

Both wheels keep total tip mass 2 kg. On the same station, coaxial round bodies have no spin effect. For j pitches of separation let x=0.25j−a. Use these lower bounds and upper masses.

| Source | M in kg | b in m | d in m |
|---|---:|---:|---:|
| Wheel tips | 2 | 0.1 | x−a |
| Reference | 2 | 0.25 | max(x,0.25) |
| Support shell | 4.174 | 0.75 | max(x,0.75) |
| Rotor ballast | 0.5 | 0.75 | max(x,0.75) |

Sum twice over j=1,2,3. At most two sites can be at each distance and each bound decreases with j. This covers an end site too. All spheres remain separate in the stated example. Apply the [ballast allowance](Mounts.md#what-provides-the-rest-of-the-wheel-inertia) to the nominal field once.

For u=2 µm, t=3 µrad and m=1 mg, [rational arithmetic](../gravity_computer/leveling.py) gives the following upward rounded costs.

| Source of torque | pN m |
|---|---:|
| Position and orientation | 4.081 |
| Change in mutual gravity from trimming | 0.047 |
| Weight in the tilted plane | 5.884 |
| Nominal ballast field | 0.600 |
| Total reserved | 10.612 |
| Remaining from 0.15 × 97.23 | **3.9725** |

An external error τ enters both the drive and mount allowances, as τ/K in c and e of the mount equations. This leaves the motor reaction unchanged. Reserve the same 10.612 pN m throughout the cycle. The mount has 89.388 pN m left. Preserve the tighter remaining sensing allowance for other wheel disturbances. Under these budgets the signed gap above 0.7086 bias units and the shutter and thermal guards carry through to both children and their loads. At 5 µrad the sufficient budget is overdrawn by 0.3525 pN m. This alone predicts no bit failure.

## Where to set zero

An untrimmed 3 µrad ground-spring offset at 0.1 N m/rad would exert 300,000 pN m at the nominal origin. A constant rest setting can instead be included in the surveyed geometry. Let E take neighboring differences, and let h and l denote ground and link rest offsets. Solve the unloaded support equilibrium

    (I + 0.05 EᵀE) ψ₀ = h + 0.05 Eᵀl.

At the largest absolute component the path Laplacian has the same weak sign, so max |ψ₀| ≤ max |h| + 0.1 max |l|. The [example offsets](../experiments/leveling.py) give 2.202565 µrad. Measure each settled frame, initialize motion about it and include its rotation in t. In this linear spring model the constant preload cancels from the shifted equations. Gravity and the programmed torques enter the subsequent evolution. This argument assumes the wheel and bob spring zeros follow the local frame.

Changes after calibration still count. If spent on that mechanism alone, the remaining mount allowance permits 0.894 nrad of ground spring drift or 17.88 nrad across a single link, rounded to the nearest displayed unit. Budget the sum when several drift together. Uncompensated horizontal acceleration acts on the same mass dipole. Spending the entire remaining wheel allowance on it gives 19.8625 µm/s², or a sinusoidal amplitude of 0.5031 µm at 1 Hz. This is a direct inertial torque estimate. A moving pin also changes the field, bearings and optical paths.

## What fails in a live calculation?

The [force solver](../experiments/leveling.cpp) rotates and translates all seven clusters in three dimensions, including the lower ballast. It sums reciprocal forces before projecting on the local tangents. An independent complex-step derivative of the potential at 70 coordinates agrees within 10⁻⁹ pN m. The [clocked experiment](../experiments/leveling.py) includes a 300 K stationary bath and timed mean optical currents. Its controls use alternating ±2 µm offsets **along the rail**, equal tilts about y and the same mass transfer at each site. The sensing threshold is fixed before the runs. No correct answer enters the feedback.

| Tilt in µrad | Transfer in mg | Mutual gravity | Wrong signs | Missed levels | Minimum signed latch |
|---:|---:|---|---:|---:|---:|
| 3 | 1 | On | 0 | 0 | 16.993 |
| 3 | 1 | Off | 36 | 36 | −19.682 |
| 60 | 1 | On | 36 | 36 | −4.078 |
| −60 | 1 | On | 28 | 28 | −4.306 |
| 60 | 0 | On | 0 | 0 | 17.835 |

The sample step is 1/8 mechanical unit. At +3 and +60 µrad the 1/4 step gives the same counts. The largest individual voltage differences are below 0.004698 and 0.003727 respectively. This comparison cannot resolve all fast support transients. A high positive tilt can produce the same error count as removing all mutual attraction.

## Can a fixed spring adjustment rescue the bit?

Yes in a more restricted installation. Rotate the **entire nominal rail**, centers included, about y by a common angle t. Put the mass dipole along y at neutral. Allow 2 µm of independent center error relative to that inclined line. Distances and projected moments are invariant under a common rotation. Thus the mutual gravity calculation uses zero relative tilt. Earth still defines the vertical.

Set the existing wheel spring's rest angle to −τ₀/K relative to its local frame, where τ₀=2amg sin(t). Keep that setting through preparation, read, hold and clearing. At +60 µrad and 1 mg the rest shift is about −11.768 µrad. The spring supplies −τ₀ in addition to its ordinary elastic torque. The residual τ₀(cos w−1) is quadratic near neutral.

The spring acts internally. If δ is the total extra external torque including Earth, charge (δ−τ₀)/K to c and **δ/K** to e. Subtracting τ₀ from both would lose the reaction. For this configuration allow 200 pN m on the mount. In the [mount estimate](Mounts.md#from-turning-to-sensing) replace 0.000232 by 0.000242. The [rational check](../experiments/mount_bounds.py) still gives forced mount angle below 120 µrad, held error below 0.00065 rad, gap above 0.7086 and forced speed below 4.055 µrad/s.

Assume |w|≤0.395 up to a first exit. The residual is at most 117.6798 × 0.395²/2 pN m. The impulse from c+g to w through 1/(s+1)² has unit mass. The same free and forced guards then give

    |w| < 0.394 + 1.28 × 0.000120 + 0.000001 < 0.395.

Continuity excludes the exit. Round each component up separately. Geometry, mass transfer and ballast take 3.480 + 0.047 + 0.600 = 4.127 pN m. Residual weight takes 9.181 pN m on the wheel, leaving **1.2765 pN m**. Full weight takes 117.680 pN m on the mount, leaving **78.193 pN m**. The spring setting must be accurate within 0.12765 µrad even if no other wheel errors consume that margin. Residual axis errors need a separate allocation.

The spring stores K(θ+τ₀/K)²/2 with θ=w−ψ. At zero relative angle the preload costs less than 6.93 × 10⁻¹⁶ J. Including terrestrial potential, the change from nominal spring energy apart from this constant is τ₀(w−ψ−sin w). With |w−sin w|≤|w|³/6 and |ψ|≤122 µrad including the two free wheel guards, this costs less than 1.23 × 10⁻¹² J per wheel on those events. Compensation supplies no sustained power. The local motor still pays for restoration.

The [common-rail trials](../results/leveling.txt) use the five-write clock, thermal increments and sampled photon counts. At +60 µrad, no adjustment gives 36 misses, the correct adjustment gives zero and the reversed adjustment gives 36. At −60 µrad the corresponding correct adjustment again gives zero. With the correct setting at +60 µrad and mutual gravity removed, 36 fail. This is a static calibration. It provides no tracking mechanism for moving axes.

## The first hardware check

Test one wheel on a tilting base. Put a calibrated trim mass inside one tip and remove the same mass opposite. Reverse the tilt, then reverse the trim. Extract one quarter of the signed double difference in holding torque near zero angle. The predicted magnitude at 3 µrad is 5.884 pN m, equivalent to 0.5884 µrad of free static twist. With a 10 cm reflected optical path the small-angle spot displacement would be about 118 nm. Calibrate the angle readout with the base fixed. Repeat with a sham trim, then with a centered dummy. Measure local vertical, support drift and the sign of the torque independently of the wheel readout. A residual larger than the reserved margin rules out that installation under these assumptions.

Even a simple wire presents a problem. For a uniform circular fiber of diameter 0.20 mm and assumed shear modulus 161 GPa, torsion stiffness πGd⁴/(32L)=10⁻⁵ N m/rad requires L=2.529 m. Tips plus ballast alone give 776 MPa axial stress. A point pendulum of that length has period 3.19 s. A 3 µrad change of the support line over the full length spans 7.59 µm, already above the pin tolerance. A freely hanging wire follows gravity. It cannot simply enforce the prescribed tilted axis. These are sizing checks, without strength, creep or fatigue qualification. A guided suspension must demonstrate the centering, low friction, stiffness and noise together before the [mass reversals](Controls.md) can identify intersite gravity.

## Which angle should we measure?

A tilt of the support sets the rotor angle only for a rigid connection. A [hanging spindle](Suspension.md) can remain nearly vertical. Measure the loaded axis before applying the spring adjustment. A separate horizontal drive then reveals how much the hub moves across the optical beam.
