# Gravity Computer SDK

Use Python 3.10 or newer. Start with the support torque, a reversible addition or a finite wave receiver. The commands evaluate distinct physical and mathematical models.

## Install

From a checkout, run the following in a virtual environment. The transport extra installs NumPy and SciPy for `balance`, `sample`, `wave` and `packet`. For the other commands, plain `python -m pip install .` suffices.

~~~sh
python -m pip install '.[transport]'
gravity-computer --version
gravity-computer add 5 3
~~~

For a [downloaded wheel](https://github.com/amazedsaint/gravity-computer/releases/latest), replace the dot with the local wheel path. Use `gravity-computer COMMAND --help` for parameters or `python -m gravity_computer` in place of the executable. The [example record](results/sdk.txt) lists reference outputs.

## Weigh the support

~~~sh
gravity-computer head
gravity-computer head --imbalance 0
gravity-computer head --site 0 --mass-g 500 --yaw-urad 400 --diameter-um 147 --json
~~~

The seven [bracket pairs](docs/Head.md) give −115.487 pN m on the central tip ring with all 500 g per station on the positive side. Equal masses cancel at neutral. Imbalance b puts fraction (1+b)/2 on the positive side. Site numbers run from 0 to 6. Negative clamp clearance means overlap.

~~~python
from gravity_computer import head
p = head()
print(p.local_pnm, p.other_pnm, p.total_pnm)
assert head(imbalance=0).total_pnm == 0
~~~

For the single-wheel bench reversal use **local_pnm** alone. Multiply by 0.2 for the signed half-difference in the 300 g and 200 g swap.

## Follow the carry and recover the inputs

~~~python
from gravity_computer import add
run = add(5, 3)
assert run.bits() == "1000"
assert len(run.trace.gates) == 53
assert len(run.trace.recover()) == 42
assert abs(run.energy.residual) < 1e-12
~~~

The reversible trace recovers the paid source pulses. The [mechanical adder](docs/Carry.md) uses a separate schedule and energy account.

## Measure a small twist

~~~sh
gravity-computer balance
gravity-computer balance --clip-first
gravity-computer balance --detector-skew 0 --beam-skew -0.01
~~~

With mirror angles of 440 and 433.436975 µrad, [exchanging the beams](docs/BeamSwap.md) gives 13.039 voltage units. Clipping first gives 7.821. Beam skew gives −4.358. Only the first clears 10. For the [simultaneous measurement](docs/CrossRead.md), the low-level function takes radians.

~~~python
from gravity_computer.handoff import cross_drive
a = (440e-6, 433.436975e-6)
print(round(cross_drive(*a, powers=(.99, 1.01)), 6))  # 12.828787
print(round(cross_drive(*a, powers=(.98, .98),
                        gains=(.9994, 1.0006, 1.0006, .9994)), 6))  # −1.559888
~~~

## Sample the two halves at different times

~~~sh
gravity-computer sample --single
gravity-computer sample
~~~

At 100 Hz ripple and 100 µs skew, [pairing exposures](docs/Sampling.md) changes the drive from −2.303923 to 12.830070.

## Bound the effect of arbitrary flicker

~~~sh
gravity-computer shutter
gravity-computer shutter --skew-us 100 --width-us 2000 --json
~~~

The [box shutter](docs/Shutter.md) bounds relative imbalance at 8.163199 ppm for 0.8 µs skew. The optimal taper gives 8.081083 ppm. At 100 µs two bursts can give a target of −11.285577.

## Check the final read window

~~~sh
gravity-computer read
gravity-computer read --skew-us 3
~~~

The [conditional latch bound](docs/Speed.md) drops from 10.415396 to 9.869672, below the threshold of 10. A unit is 51.7 mV.

## Move a mirror

~~~sh
gravity-computer spot
gravity-computer spot --incidence-deg 0
~~~

For 1 µm of normal translation the [horizontal error](docs/Moving.md) changes from +1414.2 nm at 45° to −0.019446 nm at normal incidence.

## Level a row of wheels

~~~sh
gravity-computer leveling --json
gravity-computer leveling --tilt-urad 60 --common-trim
~~~

The [static torque reserves](docs/Leveling.md) are 3.9725 and 1.2765 pN m. The trim assumes a common rail rotation and a specified imbalance direction.

## Shake the upper clamp

~~~sh
gravity-computer suspension --json
~~~

A 1 nm base drive gives 86.13 nm of hub motion in the [suspension model](docs/Suspension.md). Fitting the glass head changes the suspension point and resonances.

## Measure a mechanical leak

~~~sh
gravity-computer dither --json
~~~

With intersite gravity off, a 5 mHz drive leaves 0.087022 nrad of [differential twist](docs/Mounts.md) on the next mount.

## Plan repeated additions

~~~sh
gravity-computer line --words 2 --json
~~~

At four bits, two words require 35 wheels, 424 writes and 117.764 hours. This [resource estimate](docs/Line.md) assumes a rigid common frame.

## Ask which waves arrive

~~~sh
gravity-computer wave
gravity-computer wave --length-m 1e13
~~~

The [packet model](docs/PacketLink.md) gives child magnitudes 0.678880 and 0.679592, inside the range 0.646 to 0.714. The longer flight drops overlap from 0.999820 to 0.233596. Inspect `inputs_in_band` even when the command succeeds.

## Follow the shape that emerges from a crossing

~~~sh
gravity-computer packet 111 --fixed
gravity-computer packet 11212 --json
~~~

Each digit selects a branch. After 64 choices of arm one, compare the [minimum width](docs/Shape.md) in pump radii and the natural log of the cumulative norm ratio.

~~~python
from gravity_computer import packet
for alt in (False, True):
    p = packet('1' * 64, alternate=alt)
    print(f'{p.widths[-1]:.6f} {p.log_norm_ratio:.6f}')
# 0.088045 -17.024595
# 0.343393 -25.680245
~~~

## Bound both loaded receivers

~~~sh
gravity-computer budget --json
~~~

The [coupled model](docs/Budget.md) bounds both links and four terminals. A null bound means the sufficient strength test was inconclusive.

## Follow the difference between two symbols

~~~sh
gravity-computer tree --json
~~~

The [cubic model](docs/Diffraction.md) gives a per-terminal ceiling of 2.4378 × 10⁻⁵⁵ at depth two. Read the logarithm if the ratio underflows.

## Pay for both crossings

~~~sh
gravity-computer crossings --json
~~~

At 900 Hz and fractional radius 0.001, the [two-crossing coefficient](docs/Crossings.md) is 0.369234493875. With 2.862 × 10¹⁹ J across six pumps, the smaller fifth-order gain is below 2.357 × 10⁻⁶³. Unity in both terms requires at least 5.895 × 10⁵⁰ J.

## Distinguish deflection from energy transfer

~~~sh
gravity-computer forward
~~~

At 900 Hz and fractional radius 0.002 the [interference bound](docs/Transfer.md) is 1.447 × 10⁻³⁴ of probe energy. The smaller cubic gain is below 3.995 × 10⁻²⁹, or 4.613 × 10⁻²⁹ relative to changes in both incident fields.

## Move a gravitational pump

~~~sh
gravity-computer bright
~~~

For a 30,000 km [pump shift](docs/Bright.md) at 900 Hz, the smaller change is below 1.248 × 10⁻²⁸ of the incident pump difference.

## Narrow the receiver

~~~sh
gravity-computer passband --seconds 3600
~~~

The [filter calculation](docs/Passband.md) bounds full-record energy interference below 1.367 × 10⁻³¹ of incident probe energy for one second of averaging and 6.721 × 10⁻²⁹ for any duration.

## Time a finite window

~~~sh
gravity-computer pilots --delays-ns 1 2 3 4
~~~

Enter offsets for the central patch followed by azimuths 0°, 120° and 240°. The [interpolated delay](docs/Arrival.md) is 1.99 ns. Error amplification stays below 1.671 over the specified field.

## Size a wave collector

~~~sh
gravity-computer collector --json
~~~

A [planar disk](docs/Collector.md) needs a radius above 883,338.61 km to collect half the specified pilot norm squared.

## Separate four pilots

~~~sh
gravity-computer array --size .15 --json
~~~

Size is 2π times frequency times disk radius times 0.0000999 divided by light speed. At 900 Hz the example gives 79,602 km. The [four-pattern fit](docs/Array.md) assumes coherent illumination. Error gain ceilings are 85.79065902 for amplitudes and 136.86854445 for affine delays. Neither measures power amplification.

## Save a reproducible measurement

Append `--json` for the package version, experiment, parameters and result. Invalid requests exit with status 2. A completed calculation can return a failed physical test.

## Match a result to the research record

Save the JSON with the release commit in `SOURCE.txt`. Download all named assets to one directory, then run

~~~sh
cat SOURCE.txt
sha256sum -c SHA256SUMS.txt
~~~

Use the source archive for the [full replay](docs/Reproduction.md), raw results and proofs.
