# A mirror can move without turning

Put a mirror on a wheel and shine a laser at it from the side. The reflected ray swings when the wheel turns. Now carry the whole mirror forward by one micrometre, holding the angle fixed. A beam at 45° moves by 1,414 nm on the detector. The signal from one neighboring wheel moves the spot by only 972 nm.

The two motions become easy to distinguish if the beam comes almost straight back. At normal incidence a translation along a stationary mirror's normal changes the path length while leaving the spot in place. A twist still steers the ray through twice the twist angle.

**In a numerical experiment with seven suspended wheels, a beam 0.04° from normal preserves all 80 writes under the specified offset and vibration. Removing gravity between sites spoils 36.** These trials use powered local motors. The support, mirror and receiver are idealized. The smallest useful test is to translate a mirror while measuring its angle independently.

[Trace the ray](../examples/receiver.html) · [SDK](../SDK.md#move-a-mirror) · [All sixteen words](../results/moving.txt) · [Simulation](../experiments/moving.py)

## Follow one bit

~~~text
      load    child      parent      child     load
        ↓       ↓           ↓          ↓         ↓
   1    U       A           1          B         V    1     prepare
   1    U       A           P          B         V    1     P reads A and B
   1    U       L           P          R         V    1     L reads U,P and R reads P,V
   1   ¬L       L           P          R        ¬R    1     both children drive loads
~~~

Start with A=0, B=1, U=1 and V=0. The parent should write 1. The left child should write 0 and the right child 1. The loads have a permanent one on the outer side, so they should write 1 and 0. Here are the five absolute angles from the noisy 0110 trial in radians.

| Parent | Left | Right | Left load | Right load |
|---:|---:|---:|---:|---:|
| +0.392682 | −0.392677 | +0.392682 | +0.392682 | −0.392677 |

The apparatus maintains the parent as a source while the children move. Each station sees all the other masses, including the one it drives. The two children use the same clock and hardware with independent companion bits. No software converts a measured angle into the next command. Expected bits enter only in grading.

## Where does a ray land?

Use a top view in the local frame. Let a be the wheel's yaw relative to its mount, positive clockwise. Put a plane mirror through the hub X=(x,y,0). At zero rocking its normal is n=(cos a,−sin a,0). The source and detector stay with the mount. For incidence i take

    incoming direction       d = (−cos i, sin i, 0)
    nominal return           e = ( cos i, sin i, 0)
    positive detector axis   t = ( sin i,−cos i, 0).

The incoming line passes through the nominal hub. Solve for the hit H, reflect the unit vector and intersect the return with a detector plane at e·p=F, F=50 mm.

    H = d (n·X)/(n·d)
    r = d − 2(n·d)n
    p = H + r (F−e·H)/(e·r).

The horizontal coordinate is

    t·p = F tan(2a) + 2 sin(i−a) (n·X) / cos(2a).

The first term is the desired twist reading. The second follows by substituting e·r=cos(2a), t·r=sin(2a) and expanding sin(2i−2a). At zero yaw its slope in x is 2 sin i. Near normal incidence the unwanted term depends on the small difference i−a. At a=9.723 µrad and x=1 µm, changing i from 45° to zero changes the horizontal error from +1414.2 nm to −0.019446 nm.

For spindle tilt U=(u,v), rotate the down axis into (u,v,−√(1−|U|²)) by the shortest rotation. With n₀ the unrocked horizontal normal, the new normal has

    n_z = U·n₀,     n_horizontal = n₀ − U n_z/(1+√(1−|U|²)).

Thus rocking moves the spot vertically at first order, horizontally at second order. Both coordinates enter the photodiode integrals. The SDK uses local axes. The simulation rotates the source and detector in the laboratory. The [cross-check](../results/moving.txt) compares the two calculations at arbitrary offsets and mount angles.

## A bound that does not require a slow disturbance

Suppose |X|≤3 µm, |U|≤10 µrad, |a|≤700 µrad and |i|≤0.04°. The horizontal spot error relative to pure yaw is **below 8.42 nm** at every instant. This leaves only 1.303 nm of a 9.723 nm pointing allowance for other errors on that channel. The bound assumes a through-center mirror and fixed source line. It does not guarantee that the poses stay inside this box.

To verify it set D=0.999. The horizontal normal changes by at most δ=0.501 × 10⁻¹⁰. The reflected horizontal unit-vector components change in norm by at most 4δ by the reflection formula. Both |n·d| and e·r exceed D before and after rocking by the cosine bound. With R=3 µm the hit changes by at most Rδ(1/D+1/D²). The detector slope (t·r)/(e·r) changes by at most 4δ(1/D+1/D²). Add

    2(|i|+|a|)R/D
    + Rδ(1/D+1/D²)(1+1/D)
    + (F+R/D)4δ(1/D+1/D²).

[Rational arithmetic](../experiments/moving.py) gives 8.39719 nm from translation and under 0.02008 nm from rocking. A fast oscillation can breach an assumed velocity bound even at small displacement. We therefore integrate the exposures instead of applying a slow-mirror guarantee.

## Couple the mechanical and optical equations

Each initial word takes eight phases of 34T with T=√2300 s, about 3.624 hours in total. The line has seven [torsion mounts](Mounts.md) on 25 cm centers with yaw springs between neighbors. A wheel twists against its mount with stiffness 10⁻⁵ N m/rad. Eight balanced tips of alternating 450 g and 50 g at 10 cm radius encode a bit at ±π/8. A vertical 150 µm fiber and lower ballast allow both horizontal displacements and both tilts. This experiment sets the tip imbalance to zero. It does not assume that the 1 mg dipole of the [suspension test](Suspension.md) is harmless.

The [force calculation](../experiments/moving.cpp) uses yaw w in the laboratory, hub displacement X and downward spindle tilt U. If a tip's horizontal lever is l=0.1(sin(w+jπ/4),cos(w+jπ/4)), its center relative to the station is (X+l,U·l) to first order in U. The ballast center is (X+0.75U,−0.75). The spherical reference and support are centered 0.25 and 0.75 m above the nominal hub. Each pair contributes −Gm₁m₂/r. Differentiate with respect to all five coordinates per wheel. Omit the constant self-energy of rigid rotors. Keep the local reference and support even when switching off forces between stations. An independently coded complex-step potential checks all 35 derivatives at a nonsymmetric pose.

For either transverse direction take q=(X,θ), with X and θ now components of X and U. Use the mass and stiffness matrices M₀ and S derived from the clamped fiber. In seconds,

    M₀ q″ = −S(q−e₁Y) − 0.1 M₀(q′−e₁Y′) + (gravity force, gravity moment).

The drive Y is an imposed clamp position along the line, relative to the optical bench. All stations share the same disturbance. The other direction has zero base displacement. The static offset is present at preparation. During the last T of each sensing phase add

    Yshake(t) = A [1−cos(2π × 69 t/T)],    0≤t≤T.

The amplitude A=20 nm means a 40 nm peak-to-peak shake at 1.43875 Hz. The endpoints have zero velocity. Gravity from each moving sphere feeds back into yaw and transverse motion. The local motor reacts on the mount. The model uses ideal guides that impose translation without additional yaw moment. It drops gyroscopic coupling, changes of inertia, finite arm mass and second-order corrections to the mechanical positions.

During a read, bias the receiver by one pull, 9.723 µrad. Trace the rays over the last T, integrating translated 1 mm Gaussian spots on detectors extending 3 mm each way with a 20 µm center gap. Each [timed read](Speed.md) uses 4,792 slots, 2 ms exposures, 0.8 µs half-channel skew, adverse light modulation at the edges and a 20 ms processing delay. Compare the four normalized currents using clip(25000(Rl−Lr),−20,20). An exponential hold of time constant 0.1T weights the slots. A voltage unit is 51.7 mV. Outside read and clear, the wheel command is (π/8)tanh h and the latch tracks 16 tanh h, where h is the stored voltage in these units. This positive feedback can recover from a marginal read. The level and voltage tests therefore answer different questions.

## Try to spoil the handoff

The deterministic rows use mean photocurrents. The two noisy rows include free linear 300 K baths, a stationary initial sample and Poisson counts. The limits are 10 signed voltage units and 0.001 rad of level error. All counts are out of 80.

| Incidence | Offset µm | Shake nm | Noise | Mutual gravity | Wrong signs | Missed levels | Below 10 |
|---:|---:|---:|:---|:---|---:|---:|---:|
| 45° | 0 | 0 | Off | On | 0 | 0 | 0 |
| 45° | 1 | 0 | Off | On | 36 | 36 | 52 |
| 45° | 0 | 20 | Off | On | 0 | 0 | 72 |
| 45° | 1 | 20 | Off | On | 36 | 36 | 52 |
| 0.04° | 1 | 20 | Off | On | 0 | 0 | 0 |
| 0.04° | 1 | 20 | On | On | 0 | 0 | 0 |
| 0.04° | 1 | 20 | On | Off | 36 | 36 | 36 |

At 45° vibration alone can push a signed latch down to 5.925 while preserving every final level. With both disturbances at 0.04° the noisy run gives a minimum of 17.812 and maximum endpoint error 2.243 × 10⁻⁵ rad rounded upward. These samples establish neither a failure probability nor a tolerance for an arbitrary support spectrum.

The solver advances the linear dynamics by matrix exponentials with midpoint loads. It propagates the sinusoidal drive analytically in each step. The noisy run samples the free half-step covariance C−ΦCΦᵀ and reuses its first increment in the full step. Poses and speeds give cubic Hermite interpolation for substep optics. The sampled transverse maxima in the noisy read windows are about 1.554 µm from the static position and 2.31 µrad, per component.

The sampled peaks are components relative to the static offset. The pointing guard uses vector norms including the offset. A smooth interpolation of noisy samples misses stochastic motion inside each step. These traces do not prove that guard continuously.

In deterministic trials we double the ordinary steps per T from 4 to 8 to 16 and the read steps from 512 to 1,024 to 2,048. We use one, two and four midpoint panels over each common exposure. At 45° with both disturbances the largest latch change falls from 0.006093 to 0.000372 units, rounded upward. At 0.04° it falls from 6.09 × 10⁻⁷ to 3.67 × 10⁻⁸. Sampled angle errors can look stable because the latch saturates. The voltage convergence is the stronger check.

## Aim above the tips

A horizontal beam launched through the ring can hit a weight before it reaches the mirror. Bring it in from above with a fold inside the ring. A candidate ray aims at B=(0,4,30) mm in local coordinates. The tips extend 20 mm above the wheel. The beam center passes 4 mm to the side of the spindle. To first order the corner of a 3 mm radius beam tube is still at least 1 mm from the spindle axis near neutral. A folded path of total length 50 mm fits radially within the 80 mm inner tip radius. Use a shutter or beam dump outside the sensing interval. A complete assembly needs a sweep through both written angles to check the supports, return, beam dump and fold.

The plane still passes through the moving hub. Shift the nominal launch and detector by B. Replace X by X−B in the hit formula, measuring the ray from B. For the same pose limits use tighter alignment |i|≤0.004°. With aₘ=0.0007 rad and δ,D as above,

    |n·(X−B)| ≤ M = R + 0.004(aₘ+δ) + 0.030 × 10⁻⁵
    Δ = 4δ(1/D+1/D²).

The detector slope changes by at most Δ when the spindle rocks. The incoming path multiplies a coefficient with magnitude |sin(2i−2a)/cos(2a)| before rocking. The coefficient changes by at most Δ afterward. Thus the total horizontal error in metres is bounded by

    FΔ + M[2(|i|+aₘ)/D + Δ]/D.

This gives **less than 9.431 nm**, leaving about 0.292 nm for other errors if the full pose box is needed. In separate noisy trials with both disturbances the raised path passes all 80 writes with minimum signed latch 17.788. Removing intersite gravity spoils 36. The simulation shifts the rays, with no extra mirror mass or fold motion. The 0.04° through-center bound cannot be reused for this geometry.

A possible mirror coupon 6.4 mm square and 0.2 mm thick at 2,200 kg/m³ would weigh about 18 mg. Center it at B and it adds a horizontal first moment of about 7.2 × 10⁻⁸ kg m before the mount and adhesive. This breaks the balanced-rotor assumption. Measure the assembled moment and inertia, trim them and measure the optical path again. A 3 mm aperture radius is a clearance convention for the core of a Gaussian with tails. Measured clipping, scattering and path length changes belong in the calibration.

## What to measure on the bench

~~~text
laser → 50/50 plate → nearly normal wheel mirror
             ↓                 ↵
       split detector    independent displacement readout
             ↓
       four-current comparison ← matched reference path
~~~

Start with an enclosed beam, a plane mirror on a calibrated translation and tilt stage and a second fixed mirror. Translate by ±1 µm with angle independently monitored. Measure d(spot)/dx near normal and at 45°. Repeat near 1.44 Hz. Hold the source and detector fixed during the translation. Scan incidence through zero. A nonzero slope there at zero yaw tests the through-center assumption, beam walk, mirror shape, ghosts and parasitic rotation. Resolve 1 nm of detector motion, equivalent to 10 nrad of mirror twist. For an ideal 8 µA split current the shot noise in a 2 ms sample is roughly 2 nm of spot motion near center (1/√N of normalized difference for N≈10¹¹ electrons, divided by a slope of 1.596 per mm). Average repeated measurements and report the measured drift floor.

The return overlaps the source beam near normal. An ideal 50/50 plate passes only a quarter of launch power to the detector. Allow 40 µW before each plate for 10 µW returned, with extra allowance for losses. Fourteen continuous beams cost about 7.31 J per word before additional optical losses. Reuse the [photodiode electronics budget](CrossRead.md) and allow roughly USD 500–2,000 extra for plates, mounts and a piezo translator if independent metrology is available. These are planning estimates.

For a concrete optical test, take a 1,064 nm source and an InGaAs receiver with measured responsivity 0.8 A/W. A 1 mm Gaussian waist gives a Rayleigh range πw²/λ≈2.95 m. Over 50 mm from the waist the ideal radius grows by about 0.14 µm. Set and measure the radius at the detector, especially when comparing two arms. With 20 µW at a perfectly reflecting mirror the normal radiation force is at most 2P/c≈0.134 pN. At a 4 mm yaw lever the corresponding torque is about 0.000534 pN m. Radiation pressure, scatter and photothermal effects are absent from the simulation. Reverse the lateral aim and vary the power independently to identify torque correlated with the beam.

An independent integration of a single isolated, noiseless transverse system gives 717.22 pJ of base work per burst, 520.40 pJ dissipated and 196.82 pJ still stored at its end. Multiply the force on the rotor by base speed to obtain input power. Subtract relative viscous loss to recover the energy derivative. The balance residual is below 0.00001 pJ at both tested maximum steps. This is the mechanical disturbance budget alone. A physical motor, reset controller, references, auxiliary supports and heat removal still need a full audit. Qualify the loaded fiber and clamps before mounting masses. A successful optical calibration would leave the blinded [force experiment](Controls.md) and simultaneous loaded re-emission to demonstrate.

## What holds the reflector?

A mirror at the raised beam position needs glass, a bond and a supporting structure. Their weight changes both the moving inertia and the gravity seen by nearby wheels. The [loaded sight](Head.md) shifts the suspension point and includes a four-vane glass assembly. A fixed mass on one side of the wheel can erase the voltage margin even with this nearly normal beam.
