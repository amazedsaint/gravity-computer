# Which force carried the bit?

**The right truth table can come from the wrong force.** In the torsion experiment a moving pair of masses should attract two neighbors. Give adjacent pairs opposite electrical charges and they can do the same job. Even the full seven-site truth table passes with the gravitational interaction removed. The next experiment must change mass distribution independently of the electrical and mechanical drive.

[Try the hidden mass exchange](../examples/controls.html) · [SDK](../gravity_computer/controls.py) · [Two solvers and synthetic readings](../results/controls.txt) · [Lean identities](../formal/Attribution.lean) · [Gate and error budget](Torsion.md)

## An exact ambiguity for two sites

Use two spherical tips at each site. Their masses are m = 1 kg each, their radius from the pivot is a = 0.10 m and their pitch is d = 0.20 m. In the static Newtonian and Coulomb limits, assume separated, unpolarizable, spherical mass and charge distributions with no screening. Each tip at site i has charge qᵢ. For displacement r toward a tip at site j, the force is

    Fᵢⱼ = (G m² − kₑ qᵢ qⱼ) r/|r|³,    kₑ = 8.98755179 × 10⁹ N m²/C².

With the gravitational term deleted, opposite charges of magnitude q★ = m√(G/kₑ) = 86.1752 pC give exactly the target force. With gravity present, like charges of this size cancel it. Summing over tips and taking moments preserves both identities at every noncolliding angle and pitch. No scan of these variables alone can distinguish the two purely attractive models. Conducting spheres, grounded shields, induction, patches, retardation and radiated power require different models. In particular this counterexample does not assume that an unshielded monopole field penetrates an ideal grounded enclosure.

## A whole line can give a false positive

Set qᵢ = (−1)ⁱ q★ and delete the gravitational term while retaining the calibrated local bias. Nearest neighbors attract as desired. Sites at even separation repel. The torque field differs at long range, yet the proof for the [line](Torsion.md#how-much-disturbance-can-the-line-tolerate) uses **absolute values** for every remote rotor and for the derivative and global torque bounds. All those estimates survive these sign changes. The same finite legal programs work under the same drive and damping assumptions. This is an analytic counterexample to attributing the operation to gravity from logical tests. It relies on the specified quasi-static model.

The [experiment](../experiments/controls.py) evolves all 14 spheres by direct accelerations and independently by a midpoint torque solver. A central NAND drives two children with separate companion bits. Two further sites read the children. The four input bits give 16 words and 80 writes.

| Simulated intersite forces | Smallest signed sample in bias units | Wrong writes, both methods |
|---|---:|---:|
| Gravity | 0.845166 | 0 |
| None | −1.000031 | 36 |
| Alternating charge alone | 0.844988 | 0 |
| Gravity plus equal like charges | −1.000031 | 36 |

The analogue amplitudes need not coincide on the line. Measurements that resolve more distant interactions can provide additional checks. With gravity present and arbitrary tip charges of magnitude at most q, the absolute electrical torque is at most 12(Gm²/d)(q/q★)² from the box bound on the sum of tip forces. Allocating the entire 0.15 bias allowance to this mechanism gives q ≤ 4.14 pC as a sufficient cap. Any other disturbance reduces this allowance. This cap only addresses the ideal monopoles.

## An insert exchange with fixed external geometry

Use a calibration source with four equal-radius outer shells. The two opposite A tips follow the direction (sin φ, cos φ). The B pair lies at right angles. The receiver is the two-tip torsion balance. Keep a rigid 0.10 m arm and the same two source angles ±0.2 rad. Exchange the heavy and light inner masses between blocks.

~~~text
     receiver at zero                 driven calibration source at zero
                                            A
       1 kg                                 │
         │          grounded                │
         ●            screen          B ─── ● ─── B
         │               ║                  │
       1 kg                                 A

       ←────────────── 0.20 m ─────────────→
~~~

Each gross heavy tip is 0.9 kg, each light one 0.1 kg. The label s = +1 puts heavy inserts on A, s = −1 on B. Both assemblies have the same center of mass and axial inertia when the same four cartridges are exchanged symmetrically. The receiver twist θ is positive clockwise. For unit-mass tips let U(φ) be the torque at θ = 0,

    rᵢⱼ = (d,0) + a [j(sin φ,cos φ) − i(0,1)],       i,j = ±1,
    U(φ) = G m² a Σᵢⱼ i rᵢⱼ,x / |rᵢⱼ|³,               V(φ) = U(φ+π/2).

Both are odd under φ → −φ by reflection and relabeling. At positive φ = 0.2 they give −61.57498 and +129.67332 pN m. Write Δ = 0.8 for the mass contrast divided by 1 kg. Then

    τₛ(φ) = (U+V)/2 + s Δ(U−V)/2.

At positive angle the two torques are −42.45015 and +110.54849 pN m. The component that changes sign under both reversals is Δ(U−V)/2 = −76.49932 pN m. With K = 10⁻⁵ N m/rad this is −7.64993 µrad. This is a signed component, half the difference of the two positive-angle readings. A free settled receiver has a small correction. Solve Kθ = τₛ(φ,θ) with the sensor bias disabled.

| Pitch | Torque component at θ = 0 | Component of Kθ after settling |
|---:|---:|---:|
| 20 cm | −76.49932 pN m | −76.50509 pN m |
| 25 cm | −33.28166 pN m | −33.28321 pN m |
| 30 cm | −15.29267 pN m | −15.29311 pN m |
| 40 cm | −4.10835 pN m | −4.10840 pN m |

**A useful failed control.** Four equal 0.5 kg tips still give a drive-odd torque of +34.04917 pN m at 20 cm. A cross is not a uniform ring. Only the component odd under both operations must vanish for identical inserts.

## How to take eight readings

Choose a blinded initial configuration and direction. After decoding their signs use the following ordering or its sign reversals.

~~~text
slot i                    0  1  2  3  4  5  6  7
insert sign s             +  +  +  +  −  −  −  −
drive sign d              +  −  −  +  +  −  −  +
weight w = s d            +  −  −  +  −  +  +  −
~~~

Record the calibrated signed torque yᵢ at equal intervals and report H = Σ wᵢ yᵢ/8. The weight sums against 1, i and i² vanish, as do those against s, s i and d. This removes a separate offset and slope in each block, a common quadratic drift and swap-independent drive pickup. The quadratic statement needs equal spacing, or identical spacing within each block and the same curvature. Log actual timestamps and reject or explicitly refit schedules that violate this condition. Eight settled readings of 34 time units each need at least 3.50 hours, excluding motion, insert exchange, pump-down and thermal recovery.

A nuisance λs d enters H with coefficient one. A synthetic leak of −76.49932 pN m with that pattern produces the entire nominal signal with no gravity. For example, a receiver at q★ in the unscreened model would need an oppositely signed source charge contrast of 0.8 q★ tracking the heavy pair. The [synthetic controls](../results/controls.txt) include this non-identifiability. Attribution requires independent constraints on such effects.

## Keeping the load fixed during logic

The [eight-tip design](Balanced.md) uses two concentric squares of shells at the same radius. Each arm holds its payload throughout operation. Stored signs are related by an exterior permutation. Reversing both source and receiver mass contrasts in a separate calibration isolates their product. Hardware can still transmit angle information through elastic, electrical or magnetic paths.

## Bench decision

1. Use fixed grounded shells and a separate grounded shield. A 25 mm outer radius and 1 mm aluminum wall give about 20 g per shell. An ideal 0.88 kg tungsten sphere has radius about 22.2 mm. Reserve mass for centering and clamps, measure gross mass and centroid, and include mounts in the predicted torque. Use a restrained support and rated vacuum enclosure. These are preliminary dimensions. The [two-cell cost range](Torsion.md#first-laboratory-test) excludes custom interchange tooling.
2. Calibrate K and the optical lever independently. Measure charge, drive voltage, grounding current and local gradients. Reverse applied potentials on separate calibration runs and fit linear, quadratic and cross terms. Use matched dummy commands with the source clamped. [Westphal et al., Fig. 1 and Methods](https://arxiv.org/abs/2009.09546) used source grounding, test-mass discharge, conductive shielding and magnetic checks. Their measured suppression cannot be assigned to this design.
3. Include blinded equal-mass exchanges. Each loaded arm changes support force by about 7.85 N when the inserts move. Measure tip trajectories, height, frame deflection, magnetic susceptibility, tilt and floor response in both configurations. Repeat at the four pitches. Neither a sham swap nor a distance scan alone excludes a load-dependent artifact.
4. A proposed **1% attribution target** at 20 cm gives 0.765 pN m or 76.5 nrad for the total correlated uncertainty. A 200 V parasitic capacitor with torque V²C′/2 exhausts this at 0.0383 fF/rad of correlated slope. For 2 kg with a 1 µm center offset, Mgℓ times the correlated tilt gives 39 nrad of allowed tilt if it alone consumes the budget. The ideal 300 K RMS for eight independent equilibrium readings is √(kBT/(8K)) = 7.2 nrad. Estimate correlations and tails from real records. No noise independence is established.
5. Require measured residuals and the independently bounded correlated contributions together to fit the declared uncertainty. A failed sham, unexplained dependence on bias or tilt, or unresolved common cause blocks gravity attribution. A pass calibrates this fixture only. Repeat the isolation tests on the actual powered two-tip source and receiver with both children connected. Their total sense allowance is 9.26 pN m.

No laboratory data enter these predictions. The [free optical arm](Radar.md) addresses a different issue, namely gravitational disturbance of a radiation receiver.
