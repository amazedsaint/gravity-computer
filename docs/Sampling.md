# How a 100 Hz flicker can write a steady error

A wheel mirror leads its reference by 6.563025 µrad. Each spot falls on a split photodiode. A steady beam gives the expected positive reading. Now modulate the two powers by 2% in opposite directions. Read the right halves of both detectors 100 µs after the left halves. At a particular phase the reading reverses, even though neither mirror has moved.

[Try the timing](../examples/budget.html) · [Timing margins and controls](../results/sampling.txt) · [Reproduce](Reproduction.md)

## Why a slow latch misses the mistake

Normalize each current by the calibrated incident 8 µA. Write R,L for the wheel and r,l for the reference. The [four-current comparison](CrossRead.md) forms 25000(Rl−Lr) and limits the result to ±20 units of 51.7 mV. With simultaneous samples both products contain both beam powers, so the power changes preserve the sign.

Let the sample interval be 10 ms and the half-channel delay be δ. Choose the phase of the 100 Hz ripple so that the wheel power falls through its mean halfway between each left and right read. For point samples put a=0.02 sin(100πδ), with δ in seconds. Each R and l acquires the factor 1−a. Each L and r gets 1+a. The product difference becomes

    (1+a²)(Rl−Lr) − 2a(Rl+Lr).

At δ=100 µs the imbalance is about 628 parts per million. With angles 440 and 433.436975 µrad the predicted target is **−2.303923**. At equal angles of 440 µrad it is −15.133. Every sample sees the same phase. Filtering these samples for 47.95 seconds gives −2.305 for the positive twist. At 99.25 and 100.75 Hz the phase slips and the final voltages in this test are positive. A coarse frequency scan could miss the failure.

## Average the raw currents first

~~~text
time relative to the late right read, in milliseconds

left halves       −5.1 ─────────────────── −0.1
right halves        −5 ───────────────────── 0
                    │                         │
                 early                      late
                      average each half
                   form Rl and Lr, subtract
                       limit and hold
~~~

For each channel average two exposures 5 ms apart before multiplying. At 100 Hz the ripple contributions have opposite signs. With the fixed mirrors the target is **12.830070** at the same skew. Taking a second exposure requires a clock and storage. It does not require a change of optical path.

The following tolerances are sufficient for one sinusoid on each beam. Each amplitude is at most 2% about nominal power and each frequency is within 0.75 Hz of 100 Hz. Within a detector the two halves have identical nonnegative unit-area exposure filters translated by at most 100 µs. The early and late filters are copies, their separation is within 5 µs of 5 ms, and the late weight differs from 1/2 by at most 0.0004. The two halves must use the same weights and separation. Use at most 90 µs per exposure. Keep the full spread over all four channels under 5.2 ms.

The two-exposure response at frequency f has magnitude at most

    |cos(π f Δ)| + 2|weight−1/2|
        ≤ π(0.005 × 0.75 + 100.75 × 0.000005) + 0.0008 = B.

The common exposure filter has magnitude at most one. The effective power of either half differs from the pair mean by a fraction at most 0.02 B π × 100.75 × 0.0001 / 0.98, below 9.157 ppm. This uses the half difference of two translated sinusoids. Combining with 20 ppm residual half gain costs less than 31 ppm. The condition does not cover arbitrary flicker or independent edge jitter.

## What if both mirrors turn?

Assume each angle stays within ±700 µrad and moves at no more than 100 µrad/s, with simultaneous signed separation at least 6.563025 µrad. At any wheel time compare the reference at that instant, then move only the reference to its own sampling time. The smallest possible signed separation over the whole block is therefore 6.043025 µrad. This costs one speed allowance.

Divide each integrated current mathematically by its own effective illumination. The remainder is a positive weighted average of the spot response. The right current increases and the left decreases throughout this interval since the difference slope exceeds 157 and the absolute sum slope is below one per radian. Replacing the leading mirror by its smallest angle and the lagging one by its largest gives a lower bound on the oriented comparison, even when intensity and motion are correlated. This division is only in the proof.

The [detector bounds](Readout.md) and the sum estimate S>0.983 give a signed drive including additive error at least

    12500 × 0.98² × [(157 × 0.983 − 0.112) × 6.043025 × 10⁻⁶
                      − 4 × 0.556² × (1.000031²−1)] − 0.2 > 10.0676.

Budget 20 ms common processing delay, a 10 ms wait for the next sample and the whole exposure span. Over the final 47.958 s there are still 9.99 electrical time constants of 4.7958 s. From a signed value of −21 the end exceeds 10.066. This is only 0.066 units, about 3.4 mV, beyond the hold threshold. Real switch offsets and recovery must fit the stated budgets.

## Smallest test

Use a common tilt stage, two independent intensity modulators and the four calibrated current channels. With beam paths enclosed, inject the power ripple, sweep its phase through a full cycle and compare one exposure with two. Save raw currents, sample timestamps and held voltage. Also set equal mirror angles, turn modulation off, and move the frequency continuously through 100 Hz. Failure to reproduce the single-exposure error calls for measuring the actual filter and delay before interpreting the paired result.

When the frequency is unknown, try a [single 2 ms exposure](Shutter.md) and measure the mismatch between the two shutters directly. It requires tighter alignment in time but accepts arbitrary flicker within the power limits.

A prototype can use synchronized sampling at 200 exposures per second per half and four local pairs of storage capacitors. Measure gain, droop, charge injection and timing under illumination before adding the multipliers. Allow roughly USD 200–800 for timing and modulation electronics if a programmable optical source and four-channel acquisition are available. This is a planning estimate in addition to the optical setup. No physical measurement is reported. A suspended receiver still needs the [torque attribution controls](Controls.md).
