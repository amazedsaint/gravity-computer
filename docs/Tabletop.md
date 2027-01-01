# A tabletop test of restoration with two multipliers

Can a physical feedback loop accept a slightly wrong voltage and return a more accurate one? Two analog multipliers, two capacitors and a dual amplifier can test the restoration law in the [pumped reference model](Pump.md). Add a third multiplier to form NAND. Connect the output directly to two more such gates to test loading and reuse.

**Engineering proposal with simulated voltages.** There are no bench measurements yet. This circuit dissipates electrical energy. Its output reproduces a signed number in the reference model. The circuit neither implements the model's reversible energy transfer nor tests a gravitational interaction.

For a monotone step with a held input, see the [unequal RC and reset design](Settling.md). Equal time constants below give stable but potentially oscillatory motion.

## Why the loop restores the signal

Use P = 4 V for zero and −P for one. Start with an externally driven control F = Pf. Two feedback paths drive buffered voltages C and S. With time constant τ the target equations are

    τ dC/dt = P − C − f S
    τ dS/dt = f (C + P) − S.

Each path sees the other with the opposite coupling sign. Solving both DC equations gives

    C/P = (1 − f²)/(1 + f²)        S/P = 2f/(1 + f²).

These are the residual and useful coefficients in [rotate](../gravity_computer/pumped.py). For either target σ = ±1, the exact error is |S/P − σ| = (f − σ)²/(1 + f²). The first derivative vanishes at the target. The steady identity C² + S² = P² describes voltages. It implies no conservation of energy in the electronics.

Subtract the equilibrium at fixed F. The squared norm of the two voltage errors decays as exp(−2t/τ). With unequal positive time constants, weight the squared errors by their respective time constants and the cross terms still cancel. This proves convergence for the ideal two-state model. Amplifier delay, offsets, saturation and parasitic poles require separate checks.

## Wiring a prototype

Use a current-limited ±15 V bench supply, a common signal ground, short traces and 100 nF from each supply pin to ground plus 10 µF per rail near the board. Use buffered, adjustable DC references. The [AD633 data sheet, Rev. K, Table 1 and Figure 12](https://www.analog.com/media/en/technical-documentation/data-sheets/AD633.pdf) gives W = (X1 − X2)(Y1 − Y2)/(10 V) + Z. Check the package pinout. The table uses terminal names, with all constants in volts.

| Multiplier | X1 | X2 | Y1 | Y2 | Z | Path from W to output |
|---|---|---|---|---|---|---|
| Residual | F | 0 | 0 | S | +1.6 | RC then gain 2.5 to C |
| Signal | F | 0 | C | −4 | 0 | RC then gain 2.5 to S |
| Optional NAND control | +4 | X | +4 | Y | −3.2 | Gain 1.25 to F, no RC |

~~~text
F, S --> residual multiplier --> RC --> gain 2.5 --> C --> signal Y1
F, C --> signal multiplier ----> RC --> gain 2.5 --> S --> residual Y2
                                                     +---> child 1 X
                                                     +---> child 2 X
~~~

Each RC is a 10 kΩ series resistor and a 10 nF film capacitor to ground at the amplifier's noninverting input. Use 0.1% resistors and 1% capacitors. Use a 15 kΩ output feedback resistor and 10 kΩ to ground for gain 2.5, or 5 kΩ and 20 kΩ for gain 1.25. A [TI OPA2197 or OPA4197](https://www.ti.com/lit/ds/symlink/opa4197.pdf) accepts the rails and has 10 MHz typical gain bandwidth. The multiplier's typical 1 MHz bandwidth exceeds the RC corner of 1.59 kHz. Check loop behavior on the assembled board. Keep multiplier loads above 2 kΩ and both common-mode and differential inputs within ±10 V. Disconnect the external F drive before adding the NAND control.

The optional third row gives F = −P + (P − X)(P − Y)/(2P). Thus for x = X/P and y = Y/P the control is exactly (xy − x − y − 1)/2 at unit reference. No comparator, division chip or digital regeneration is used. Drive the two child Y inputs independently. Both children share one buffered parent node. They cannot independently extract the parent's full power and a short on one input can affect the other.

## What would count as evidence?

1. **Characterize the parts first.** Warm up, record temperature and rail voltages, check grounds, then open the feedback paths and substitute DC sources. Measure each W, gain and time constant separately. Sweep both multiplier differences across the operating range, including both signs and zero. Trim once for the entire run. Record residuals on a separate grid. A finite grid cannot establish a uniform component bound.
2. **Close just the two feedback paths.** Sweep F from −6 to +6 V and back. Use a high-impedance meter with 1 mV resolution or better. Record F, C and S after at least 2 ms. At +3.6, +4 and +4.4 V expect S near 3.97790, 4 and 3.98190 V. Repeat at negative F. To resolve the curvature, require repeatability within 2 mV, including drift, and compare the measured increments to predictions within 5 mV. If this fails, report it and try a wider sweep. As a control, disconnect C from signal Y1 and ground that input. Now S should track F with unit slope. An unchanged flat response suggests clipping or a measurement fault.
3. **Test a full gate.** Drive X and Y at all four sign pairs, then independently at 90%, 100% and 110% magnitude. Log the inputs, control and both outputs. The three negative answers should stay between −4.4 and −3.6 V and the positive answer between +3.6 and +4.4 V. No word-dependent calibration.
4. **Try two live children.** Switch all four independent inputs through every ordered pair of the 16 words. Capture the parent and both child signals simultaneously at ≥1 MS/s, with a separate DC accuracy check. Require each signal inside its target band from 1.6 to 2 ms after the last input edge. Repeat while changing only one child's partner. Log any parent shift, overshoot, ringing, heat or drift. A wrong sign, late settling or out-of-band signal rejects that operating point. A passing test covers those loads and transitions only.

### A conditional static margin

Suppose the two normalized inputs are each within e = 0.1 of their targets. Refer all static errors in each row, including references and gain, to an equivalent additive voltage of magnitude at most δ at W before its nominal gain. At any equilibrium the control error is at most

    β = 2e + e²/2 + 1.25 δ/P.

This follows by expanding the two input factors, each nominally 0 or 2. At fixed actual f the DC coefficient matrix has rows (1,f) and (−f,1), so its inverse has norm 1/√(1+f²). For β below one, set D = 1 + (1 − β)². The normalized signal error is at most

    β²/D + √(2/D) × 2.5 δ/P.

With δ = 50 mV this is below 0.06514, enough to feed another settled gate under the same assumptions. This is a conditional invariant interval, with no guarantee of convergence for arbitrary voltage-dependent errors. **The data sheet alone cannot guarantee it.** The 25 °C total-error specification of 2% of 10 V full scale permits a 200 mV envelope. At f = 1, adding +200 mV at both feedback W outputs gives S = 4.5 V, a failing example in that loose error model. Selecting parts or calibrating offsets may be necessary.

## Resources and noise

- Allow roughly USD 15–35 per multiplier, USD 5–15 per dual or quad amplifier package and USD 20–60 for board, references and passives on the first prototype. Plan for USD 55–145 for the two-path test and about USD 200–500 for three complete gates with shared references. These are planning allowances, excluding bench instruments, labor and shipping.
- A two-path board could fit on 10 × 10 cm. At typical no-load currents of 4 mA per multiplier and 1 mA per amplifier, the two-path core draws about 0.30 W and three gates with nine active amplifiers about 1.35 W, excluding spare channels, references, supply losses and loads. At 500 words/s this is about 2.7 mJ per three-gate evaluation. Measure both rail currents over the full dwell before quoting efficiency. The capacitors store only 12.8 nJ per gate at ideal equilibrium, since their voltages are C/2.5 and S/2.5.
- At 300 K the RC equilibrium scale √(kT/C) is 0.64 µV per capacitor. The multiplier's typical 90 µV RMS output noise over 10 Hz to 10 kHz corresponds to 225 µV after gain 2.5 before allowing for filtering and feedback. These are component scales. Measure the actual spectrum, low-frequency drift, supply coupling and sensitivity to cable motion. Millivolt offsets can dominate. No gravitational strain, optical phase lock or seismic isolation enters these equations.

## Reproduce the numerical predictions

From the repository root with NumPy installed, run `python experiments/tabletop.py`. The [script](../experiments/tabletop.py) solves the static linear equations independently of the SDK and integrates the actual multiplier and RC equations using classical RK4. The [record](../results/tabletop.txt) compares 8, 16 and 32 steps per time constant. Starting from each old ideal equilibrium, all 256 simultaneous transitions reach less than 9 µV maximum sampled error at 1.6 ms on the finest grid. At 0.4 ms the worst sampled error still exceeds 0.4 V. Peak sampled differential drive is under 8.54 V. These are idealized calculations with instantaneous gain, infinite input impedance and zero wiring delay. They provide a timing target for the bench test.

## Independent circuit simulation with loading

Run `ngspice -b examples/tabletop.cir` with [this netlist](../examples/tabletop.cir). The behavioral model adds one 1 MHz multiplier pole, one 4 MHz closed-loop amplifier pole, 10 MΩ differential multiplier inputs, 10 Ω amplifier output resistance, 100 pF parent wiring and a 1 MΩ scope input. These are test assumptions. The model omits rail clipping, current limits, offsets, temperature drift, shared supply coupling and component spread.

The parent changes from 01 to 11 in 1 µs. The left child has partner 1, the right has partner 0. In the window 1.6–2 ms after that edge the parent reaches +3.99998 V and both children are within 10 µV of −4 V. In a **simulation-only** overload control change Rscope from 1meg to 20. The predicted parent reaches only 3.20 V and fails admission. The ideal driver would supply 160 mA in that calculation, outside the model's credible range. Do not apply this overload to the prototype. The [measurement output](../results/tabletop_spice.txt) records both cases. They illustrate why loading and isolation have to be measured.
