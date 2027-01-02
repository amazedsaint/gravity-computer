# A carry that stays on its wheel

To pass a carry, leave one torsion balance turned where it is. Start the next addition eight places along the line. Its first operation senses the gravitational pull of that same balance. There is no conversion from an angle to a digital instruction between additions.

**The model adds two four-bit words and an incoming bit in 64 ticks.** All 512 trials passed every write. The final 35 wheel labels identify both operands and the incoming bit. Local optical sensors, powered electrical memory, electrostatic drives and a clock do substantial work. Gravity between the masses is the only intersite data channel in this simulation. No experiment establishes that isolation yet.

These trials use fixed supports. The [moving line](Line.md) runs the same clock twice on a common yaw suspension with local references, thermal motion and shuttered detectors.

[Run the adder](../examples/carry.html) · [SDK](../gravity_computer/carry.py) · [One record per trajectory](../results/carry.csv) · [Failures and refinements](../results/carry.txt) · [Lean](../formal/Carry.lean)

## Wiring by position

Index 8n+3 wheels from zero. Initially all hold true except site 1 for the incoming carry and sites 8j+5, 8j+9 for operand bits Aⱼ, Bⱼ, starting at the low end. At digit j count from 8j. Its guards at 0 and 10 are true. A dot keeps the drive, N writes NAND of the two neighbors, and & writes AND. Active sites are never adjacent. Each row runs simultaneously.

~~~text
Local sites     0 123456789 10
At entry        1 p111a111b 1

 1   .N...N.&.      9   .N.&.&.N.
 2   N.&.&.N.&     10   &...N.&.N
 3   .N.&.N.N.     11   ...N.&..&
 4   N...N.&..     12   .&..N.N..
 5   .N.N.N.&.     13   ..N..&.&.
 6   &.&.&.N..     14   .N....&.N
 7   .&.N...&.     15   .....&.N.
 8   &.N.N....     16   &.....N..

At exit         1 sshijkc1c 1
Next left guard          ↑
~~~

Here s is the sum bit, c is the outgoing carry, k is its complement, and h,i,j distinguish histories. Local site 8 is the next left guard. Site 9 becomes the next site 1. The next site 2 was the right guard, so it is ready for the first write. The next digit may consume site 9. Everything in local sites 1 through 8 survives.

| p | a | b | Retained sites 1 to 8 | Shared site 9 |
|---|---|---|---|---|
| 0 | 0 | 0 | 00101101 | 0 |
| 1 | 0 | 0 | 11111101 | 0 |
| 0 | 1 | 0 | 11011101 | 0 |
| 1 | 1 | 0 | 00110011 | 1 |
| 0 | 0 | 1 | 11101101 | 0 |
| 1 | 0 | 1 | 00111011 | 1 |
| 0 | 1 | 1 | 00101011 | 1 |
| 1 | 1 | 1 | 11111011 | 1 |

Each record satisfies s + 2c = p + a + b. Multiply by 2ʲ and sum. Interior carries cancel, giving A+B+p₀ with the high carry included. In 15+0+1 every digit has inputs (1,1,0), leaving four copies of 00110011 and a high carry of one. The result is 16. Gravity removed returns 16 on this example too, with a wrong history. Test all words and the records.

The schedule came from a finite Boolean search. Choose a hold or operation at each site and tick, shared across all eight trials. Constrain neighbors to hold on a write, require both output pairs and guard, and separate every pair of trials with the same input population by a retained label. The witness and [explicit Lean rows](../formal/Carry.lean) suffice to check it without a search solver. Lean checks the guard, output pairs, sum relation and injectivity of the retained tuple, then inducts on digit lists for arithmetic and operand recovery. For nonempty lists the first tuple also identifies the initial carry.

**Cost of discarding history.** A [12-tick circuit](../gravity_computer/carry.py) uses 6n+3 wheels. Its retained tuple is (s,s, population equals one, complement of c,c,1). It determines the population exactly. For population one or two at the lowest digit three triples coincide. At higher digits the incoming carry is known, leaving at most two input pairs. The product 3 × 2ⁿ⁻¹ is attained with population one at every digit. Recovering arbitrary inputs would need at least n+1 extra binary labels in the worst case. This count concerns final labels only. The 16-tick construction trades two more wheels and four ticks per digit for an explicit record. There is no claim of minimality, microscopically reversible dynamics or history carried by gravitational radiation.

## Why an incorrect machine can show the right answer

The settled gravity-off control sets the sensed angle to the positive bias B at every write. An N operation therefore writes one and an & operation writes zero, independent of the operands. Read the last operation on each column of the 16 rows. At the end of each digit the nine local labels are `011110111`. The first eight survive. The ninth becomes the next input and can be overwritten, except at the high end of the line. The first two disagree, which immediately rules out a valid record. Site 1, the sum copy used by the display, is always zero. Site 9 is always one.

For n digits, let M = 2ⁿ. The display therefore returns M for every choice of A, B and incoming carry p. Each operand ranges from 0 to M−1.

| Carry in | Condition for accidental success | Number of ordered pairs |
|---:|---|---:|
| 0 | A + B = M | M−1 |
| 1 | A + B = M−1 | M |

Exactly 2M−1 of the 2M² trials pass a sum-only test. With four digits that is 31 of 512. Requiring agreement between the duplicate sum labels catches every trial in this control. This is an exact property of the positive-bias settled model. It cannot establish force attribution in hardware. The [charge-only counterexample](Controls.md) illustrates why a separate blinded mass test is necessary.

## What moves the mass?

Use the [eight-tip geometry and force certificate](Balanced.md). Centers are 0.25 m apart. Tips at radius 0.10 m alternate 0.45 and 0.05 kg. Store true at +π/8 and false at −π/8. Each wheel has inertia 0.023 kg m² and stiffness K = 10⁻⁵ N m/rad. With time scaled by 47.9583 s the equation is

    θ″ + 2ζθ′ + θ = command + torque/K + error.

Sum G mᵢmⱼ(yᵢΔx−xᵢΔy)/distance³ for all interacting tips, using receiver coordinates relative to the hub. A neighboring true contributes −97.23273 pN m at neutral angle, false the opposite. During sensing command B = 9.723 µrad. With signs ±1 the net angle in bias units is approximately 1−left−right. Its sign gives NAND. Every site interacts, including both guards and all held records.

## Powered retention

A passive capacitor would need to hold a small voltage for days. Model a powered differential pair with positive feedback. Let h be capacitor voltage divided by twice the thermal voltage, about 51.7 mV near 300 K. For matched exponential transistor currents the normalized current difference is tanh(h+δ). Buffer the output to 16 times that voltage unit at full scale. A resistor feeding a capacitor gives the following equations by charge balance, with RC time τ in mechanical units. The split photodiode has 0.5 mm spot radius and 0.5 m focal length. Let s be the programmed polarity ±1.

    τ h′ = −h + target + e
    tracking target = s clip(500 erf(1000√2 tan(2θ_measured)), −20, 20)
    feedback target = 16 tanh(h+δ)
    write and hold command = (π/8) tanh(h+δ)

One tick tracks at positive bias for 34 units and writes under feedback for 34. Polarity affects only the stored voltage. Held wheels stay under feedback. Prepare the rails at ±16 with an external loader and allow 34 units for the masses to follow. End with 34 units of grounded targets and zero drive. The code uses τ = 0.1, about 4.80 s, obtainable nominally with 1 MΩ and 4.8 µF. The electronics must supply the buffers, optical readout and up to 280.25 V on the opposed electrodes.

### Why finite tracking time works

Assume |δ| ≤ 0.1, |e| ≤ 0.2 and 0 < τ ≤ 0.2. The interval |h| ≤ 21 is invariant. For the [mechanical envelope](Balanced.md#an-interval-that-survives-writing) take constant damping ratio 0.96 to 1.04, extra sense torque at most 0.15b where b = 97.23 pN m, measurement error at most 0.04B and write error at most 0.00025 rad in command. The absolute response mass is below M = 1.00005 with tail F(t) = (1+0.75t) exp(−0.75t)/0.75².

At every time from 33 to 34 the most recent 16 units start at or after 17. Receiver angle throughout those 16 units is below 0.0001 rad by the F(17) bound. In pN m units K = 10⁷. The signed measured angle divided by B is at least

    1 − [M(1.87+0.27+0.295+0.15b) + (532+4b)F(16) + 0.4 K F(33)]/b − 0.04
    > 0.783.

The terms cover two neighbor errors, distant torque, receiver displacement, nuisance torque and history. Using only 0.77B in the optical law, tan x ≥ x and the cubic lower bound for erf give signed target including error above 11.73. From −21 the signed voltage exceeds 11.73−32.73 exp(−5) > 11.5. At 11.5 the worst feedback derivative points inward since 16 tanh(11.4)−0.2 > 11.5. Saturation deficit in command is below 10⁻⁸ rad. The resulting written error is below

    M(0.00025001+532/K)+0.8 F(34) < 0.00031 rad.

This restores the required 0.001 rad neighbor margin. The induction applies to finite legal schedules while the budgets hold. The [fraction checks](../results/balance_bounds.txt) bound the constants. At 1 MΩ, 0.2 normalized units permit 10.34 nA of equivalent unmodeled current. The equilibrium capacitor noise scale √(kT/C) is about 29 nV at 300 K. That estimate excludes active-device noise, offsets, switching injection and correlated forces.

## What was tested?

The [time integrator](../experiments/carry.cpp) computes equal and opposite tip forces and their two torques. It advances the exact critically damped mechanical solution and RC relaxation for frozen midpoint forcing. The primary run uses 34 substeps per phase. Its [512 rows](../results/carry.csv) report final labels, minimum signed sample, maximum written error, energy and peak residual angle after clearing. The [controls](../experiments/carry.py) include a separate one-force approximation at each commanded configuration. This approximation drives the browser and is also evaluated independently in NumPy for all one-digit inputs. There are no intermediate bit tests in either propagation law.

| Model | Trials | Bad writes | Incorrect final records | Wrong sums |
|---|---:|---:|---:|---:|
| Four digits, dynamics | 512 | 0 of 108,544 | 0 | 0 |
| Four digits, settled | 512 | 0 | 0 | 0 |
| Settled, no gravity | 512 | 44,800 | 512 | 481 |
| Settled, uniform tips | 512 | 44,800 | 512 | 481 |
| Settled, remove pair 9–10 after tick 16 | 512 | 10,992 | 512 | 256 |
| Two digits, dynamics | 32 | 0 of 3,392 | 0 | 0 |
| Two digits, same delayed cut | 32 | 404 | 32 | 16 |
| Two digits, τ = 100 | 32 | 1,412 | 32 | 24 |

The cut deletes both directions of one force after the first digit. All 53 first-digit writes pass. It is a numerical intervention. Real gravity cannot be switched off pairwise. Across four-digit dynamics the minimum signed reading exceeded 0.99776B. Maximum written error was below 2.193 × 10⁻⁵ rad. Four test words at 34, 68 and 136 steps per phase agreed in sampled and final angles to 10⁻¹⁴ rad. Long settling can hide transient errors. Heat uses exact energy decay over each frozen substep, so the balance tests the forcing approximation, with no independent calorimeter.

## Physical scale and falsification

Four digits occupy 8.5 m between end hubs and carry 70 kg of tips. Light crosses the line in 28.4 ns. A phase lasts 1,631 s. There is no uniform instantaneous-gravity approximation as n tends to infinity. Each 0.45 kg tip at 20 mm radius has compactness about 3.3 × 10⁻²⁶.

The 130 phases including loading and clearing last 58.882 hours. Net mechanical work is about 380.89 µJ. Nearly all becomes damping heat. Peak residual angle is below 2.4 × 10⁻¹⁴ rad after ideal clear. A continuously illuminated 10 µW sensor per site already costs 74.2 J. With 1 MΩ and 4.8 µF the 35 feedback capacitors together store about 58 µJ at |h| = 16. Real conversion losses and amplifier quiescent power are unknown. Export the record before clearing to preserve it. Constant per-site power over 32n+2 phases costs order n² energy.

Start with two shielded wheels and the [blinded contrast and pitch protocol](Balanced.md#what-to-measure-first). Then test a single tracked receiver under both polarities, recording input current, output and held angle through a full 59-hour exposure. Vary temperature, source reaction torque and the presence of the second load. Ground the latch and measure the residual. Compare all writes under real masses, equal masses and sham exchanges. Require the measured error envelope, including support motion and charging, throughout the entire hold. A failure of isolation or retention blocks scaling even with a correct adder table.
