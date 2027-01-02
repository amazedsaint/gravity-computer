# When the support outweighs the signal

A balance cannot tell why a mass was put beside it. A weight intended to steady a mirror can pull harder than the wheel sending the bit.

Put 500 g to one side of each station in a seven-wheel line. At the central wheel the local weight gives −170.162 pN m of yaw torque. The six other supports give +54.676 pN m. The net −115.487 pN m can overwhelm the 97.23 pN m signal from one neighbor. Looking only at the nearest weight would badly misestimate the error.

**Split the weight into two reflected halves and its torque on a centered, neutral tip ring vanishes exactly.** In a simulation that includes a glass mirror assembly and the attraction of the surrounding hardware, this arrangement passes all 80 writes. Putting the weight entirely on the positive side spoils 28. Reversing that choice spoils 36. These are sampled results for a powered gravity link. They leave the material strength, mount reactions and force attribution to be tested.

[Move the weights](../examples/head.html) · [SDK](../SDK.md#weigh-the-support) · [Raw results](../results/head.txt) · [Numerical experiment](../experiments/head_check.py)

## Give the mirror a place to sit

The [optical lever](Moving.md) reads a mirror 30 mm above the hub with the beam aimed 4 mm to one side of the spindle. Simply gluing on a small glass square gives the rotor a heavy side. Use a square post and four identical vertical vanes. All dimensions refer to the loaded configuration.

~~~text
              fiber                       top view at the beam
              │                                      +y
   33.2 mm  ┌─┼─┐                                    │
   30.0 mm  │ │ │ ← beam                     mirror  │ ← beam from +x
   26.8 mm  └─┼─┘                                 ───■───
              │ post                                 │
    0.0 mm ───┴─── tip plane                         │
~~~

The post is 1 mm square and 33.2 mm tall. In millimetres one vane occupies −0.2≤x≤0, 0.5≤y≤7.2 and 26.8≤z≤33.2. The other three are its rotations by quarter turns. Use density 2,200 kg/m³. One vane weighs 18.8672 mg. The post weighs 73.04 mg. Total glass is 148.5088 mg. There is no axial hole for the fiber. The fiber terminates at the top of the post. The drive and readout model assumes rigid bonds, negligible coating mass and an optically flat reflecting face.

A quarter turn sends (x,y) to (y,−x). Adding its four images cancels both horizontal first moments, both products with z and the xy product of inertia. The two transverse inertias are equal. The glass has no preferred heavy side in uniform gravity. Its fourfold shape can still couple to nonuniform fields.

For vane thickness d, radial endpoints y₀,y₁, post side b and individual masses mᵥ,mₚ the added spin inertia is

    Iglass = 4mᵥ(d²+y₀²+y₀y₁+y₁²)/3 + mₚ b²/6
           = 1.4141321 × 10⁻⁹ kg m².

Scale down the density of the 80–100 mm radius spherical ballast shell by a uniform fraction Iglass/0.00268. This ideal adjustment removes 0.25661 mg and keeps the total wheel spin inertia at 0.023 kg m². A localized drill hole would break the symmetry. Measure the assembled tensor and trim the actual unit.

## Move the suspension point too

The weight hangs from the top of the post. Let H=0.0332 m and let m denote the trimmed ballast mass. The tips are at depth H, the ballast at H+0.75. For blade height h=0.0064 m the mass, first moment and transverse inertia about the new pin are

    M = 2 + m + mₚ + 4mᵥ
    P = 2H + m(H+0.75) + mₚH/2 + 4mᵥh/2
    J = 0.01032 + 2H² + 0.00268 − Iglass + m(H+0.75)²
        + Iglass/2 + mₚH²/3 + 4mᵥh²/3.

Use the [clamped fiber matrices](Suspension.md) with these SI values. At 147 µm diameter the effective loaded shear modulus of 31 GPa and torsion constant 10⁻⁵ N m/rad give length 142.112 mm. The clearance below the reference is 24.688 mm, enough for a nominal 20 mm clamp. A 150 µm fiber leaves less than 13 mm. The 147 µm choice carries **1.437 GPa**. The post carries about 24.4 MPa on its nominal section. The fiber joint, surface flaws, local stress concentration, creep, post compliance and safety margin still need a separate qualification.

The two transverse natural frequencies are 0.578267 and 1.582681 Hz. If the top displacement is X and downward spindle tilt U, the optical hub displacement is X+HU. At angular position w give a point its clockwise rotated lever (x,y) and vertical coordinate z measured upward from the pin. To first order in U its position relative to the nominal attachment is

    (X₁+x−zU₁, X₂+y−zU₂, z+U₁x+U₂y).

Differentiate the potential −Gmᵢmⱼ/r using these coordinates. The five generalized forces per rotor drive yaw, both displacements and both tilts. The [pair sum](../experiments/head.cpp) treats separated spheres exactly by their centers. It represents each glass solid by its centroid for gravity and uses the integrated solid moments for inertia. A complex-step derivative in coordinates referenced to the tip plane checks all 35 forces. A tensor-product volume quadrature checks the moving glass in the field of the local fixed masses, keeping each fixed fold at its centroid. At imbalance 0.75 over 31 yaw angles the largest difference between order eight and the centroid calculation is about 3.05 × 10⁻⁷ pN m. This limited check does not enclose the entire trajectory.

## Where the false bit comes from

Index stations 0 to 6 along x with pitch 250 mm. Each wheel has eight spherical tips at radius a=0.1 m, alternating 450 g and 50 g. At yaw w the kth tip lever is (x,y)=a(sin(w+kπ/4),cos(w+kπ/4)). Fixed hardware at each station consists of

* two 8 mm glass cubes centered at (32,±4,30) mm, one to represent a fold and the other its mass counterpart,
* two spherical bracket loads of radius 20 mm centered at (84,±35,45) mm with masses 250(1±b) g.

The bracket loads are a controllable test of nearby mass. The drive fixture holds their centers in the laboratory, separately from the twisting mount. Varying b represents centered, spherically symmetric mass substitutions, with an empty position when its mass is zero. The heaviest case has mean density about 14,921 kg/m³, below that of tungsten. The 45 mm height leaves a nominal vertical clearance of 5 mm above a 20 mm radius tip even if their projections cross. The cubes model mass. The cubes touch at y=0 and represent a bonded block. The optical model steers rays with the mount while this block stays fixed. A 120 µrad mount turn at 32 mm moves a point about 3.8 µm. A working fold must reconcile those frames. A 3 mm beam radius leaves only 0.2 mm of vertical margin at neutral. Shutter the beam outside the read and check the return path.

At a vertical wheel the yaw torque of a source m at (X,Y,Z) on one tip mₖ in pN m is

    66.743 m mₖ (Xy−Yx) / [(X−x)²+(Y−y)²+Z²]^(3/2).

Coordinates are in metres and masses in kg. For a source j sites away add 0.25j to X. At w=0 reflection y→−y preserves tip mass and distance and reverses the numerator. Pairing the bracket sides therefore leaves b times the positive-side torque. This works separately for every station including the ends. It also cancels the field of a reflected fold pair at neutral. The rotating glass need not be invariant under reflection. The argument here concerns the tip ring.

## A bound for imperfect hardware

During sensing take |w|≤0.0004 rad for the receiver, and top displacement at most 3 µm and tilt at most 10 µrad in vector norm at every site. Other wheels can turn through any yaw. Suppose the bracket masses at each site keep their total and |b|≤0.005 independently. Allow up to 5 µm of placement error per bracket sphere. Assume exactly reflected nominal fold cubes and no extra hardware. Under these conditions the **direct added yaw torque is below 3.30 pN m**. It is measured against the same tip and trimmed ballast poses with this hardware absent. A bound on that torque does not by itself bound changes in the poses or the motor reaction.

The [rational calculation](../experiments/head_bounds.py) encloses each neutral square root between consecutive multiples of 10⁻¹² m. For the mass error use the sum of absolute positive-side torques over source stations times 0.005. For geometry, tip displacement plus bracket error is at most

    3 µm + H × 10⁻⁵ + 0.1 × 0.0004 + 0.1 × 10⁻⁵ + 5 µm < 50 µm

with products in metres. Tangent change is at most 0.1 × 0.00041 m. If D is the neutral center separation reduced by 50 µm, the force vector r/|r|³ has derivative norm at most 2/D³ along the interpolation. Each tip-source pair costs at most

    66.743 mₖ m a (0.00041/D² + 0.0001/D³).

For the fold volumes the zero at neutral is exact. Integrate the same bound using D≥0.06 m locally and D≥0.25j−0.14 for j sites away. For direct torque on the rotor glass use mass below 0.15 g, yaw lever below 7.4 mm and minimum local distances 20, 80, 210 and 700 mm to the folds, brackets, reference and support. At any foreign station the full mass is below 9.3 kg and the relevant distance from the glass is at least 0.25j−0.109 m. Use this same distance for the pull of remote glass on the receiver tips. Count at most two sites at each of the three nearest pitch distances. The coaxial ballast has zero yaw lever.

| Added term | Upper bound in pN m |
|---|---:|
| Independent mass mismatch | 1.136 |
| Bracket position and receiver pose | 1.799 |
| Fold cubes on the tips | 0.025 |
| All external bodies on moving glass | 0.092 |
| Remote moving glass on tips | 0.238 |

These estimates use upper masses and full volumes. The subtotal does not include a shaft below the wheel, tip arms, wiring, adhesive, the Earth's gradient or support vibrations outside the pose limits.

## Follow two independently loaded children

The [seven-station clock](Moving.md) prepares 1,U,A,1,B,V,1. The middle wheel reads A and B, then the two children read the parent together with their own companion bits U and V. Each drives a further wheel whose other input is one. Gravity acts in both directions throughout. Electrical work restores the levels. The expected word is used only in grading.

Drive all clamps along the line with 1 µm offset and 20 nm amplitude times 1−cos(2π × 76 t/T) in the last T=√2300 seconds of each read. This is about 1.585 Hz. Use a 0.004° raised beam, 300 K linear baths and photon counts. The table counts five reads per word across 16 words. The limits are 10 signed voltage units and 0.001 rad of endpoint error.

| b | Intersite gravity | Wrong signs | Missed levels | Low voltage | Minimum signed latch |
|---:|:---|---:|---:|---:|---:|
| +1 | On | 28 | 28 | 44 | −3.892 |
| 0 | On | 0 | 0 | 0 | 17.809 |
| 0 | Off | 36 | 36 | 36 | −18.365 |
| −1 | On | 36 | 36 | 52 | −3.516 |

Removing intersite gravity keeps all local pairs and Earth weight. In word 0110 the parent, left child, right child and loads finish near +0.392677, −0.392672, +0.392677, +0.392678 and −0.392672 rad. The two loads distinguish the outputs. In the noisy centered case the largest sampled displacement component relative to the offset is 1.675 µm with 76 cycles, versus 0.193 µm with 69 cycles. These are sampled components. They cannot certify the continuous vector bounds above.

Deterministic refinement uses 2, 4 and 8 ordinary steps per T and 256, 512 and 1,024 steps during the read, with one, one and two common exposure panels. The maximum voltage change drops from 1.74 × 10⁻⁶ to 9.62 × 10⁻⁸. The largest sampled displacement component changes from 1.650 through 1.675 to 1.687 µm. The saturated final wheel angles alone would hide the difference. One stochastic sample per word gives no rare-failure estimate.

## An experiment before a powered gate

[Build the virtual bench](../examples/bench/README.md) to check the geometry, signs and detector scale. It isolates one wheel and its two fixed test masses. The predicted separation of the two settled laser spots is about 681 nm at a 50 mm optical distance.

Hold one suspended wheel near neutral in a calibrated torque balance. Put two separately grounded positions on a fixed test fixture at the specified bracket centers. With only the local pair installed, reverse b between +0.2 and −0.2 using spherical inserts. The predicted half-difference is −34.032 pN m. With 10⁻⁵ N m/rad stiffness this corresponds to −3.403 µrad in the small-angle static approximation. Read near normal incidence and reverse the direction of the substitution in blinded blocks. Recenter the wheel and determine the local torque slope. Repeating at b=0 with matched inserts is a null test. A correlated tilt of the fixture, charge or magnetic pickup can imitate the signal. Include sham substitutions and the [force controls](Controls.md).

Use the [mirror bench](Moving.md#what-to-measure-on-the-bench) first. Survey both seats within 5 µm and compare masses within 2.5 g for a total of 500 g. Allow roughly USD 500–2,500 for machined seats, test inserts and survey fixtures if the balance and displacement metrology are available. This is a planning estimate. The sight also needs bond qualification, beam-clearance tests through the full turn, inertia trimming, measurement of guide reactions and thermal drift before a working loaded assembly can be claimed.
