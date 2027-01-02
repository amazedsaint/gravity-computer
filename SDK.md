# Gravity Computer SDK

Start with a sum. When a gate turns two bits into one, three different input pairs can give the same NAND answer. A reversible machine must keep a record somewhere. The SDK lets you inspect that record, count every pulse fed into the circuit and check the energy balance.

The receiver experiments compare mirror motion, measure a wave over a finite disk and follow the shape selected by two crossing pumps. A detector can report the right number even when a pump would emit a different waveform. None of these tests establishes that gravitational radiation can operate a reusable NAND gate.

## Install

Use Python 3.10 or newer. Download the wheel from [GitHub Releases](https://github.com/amazedsaint/gravity-computer/releases/latest). In a directory containing just that wheel, run the following in a POSIX shell.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install ./gravity_computer-*-py3-none-any.whl
gravity-computer --version
gravity-computer add 5 3
~~~

The add, budget, tree, shutter, crossings, read, line, forward, dither, bright, leveling, passband, suspension, pilots, spot, collector, head and array commands need only the standard library. To run the receiver models, install the same wheel with NumPy and SciPy.

~~~sh
python -m pip install "$(ls ./gravity_computer-*-py3-none-any.whl)[transport]"
~~~

From a source checkout use `python -m pip install '.[transport]'` instead. On platforms without the shell commands above, pass the actual wheel path with `[transport]` appended, inside quotes. You can replace `gravity-computer` with `python -m gravity_computer` in any example.

## Follow the carry and recover the inputs

~~~python
from gravity_computer import add

run = add(5, 3)
print(run.result, run.bits())       # 8 1000
print(len(run.trace.gates))         # 53
print(len(run.trace.recover()))     # 42
print(run.energy.residual)          # 0.0
~~~

Five is 101 and three is 011. The lowest bit makes a carry. Each higher bit passes it on. The fourth output bit therefore matters. The default input width is the smallest that fits both operands, with at least one bit. Give an explicit width to include leading zeros. The helper accepts unsigned operands with widths from 1 to 32. This limit belongs to the example scheduler. It makes no claim about a physical device.

The sum comes from reading the terminal pulses. The circuit records the unused ports and gate histories. Walking backward recovers the 42 paid source pulses, including repeated launches needed for clock alignment. Supplied energy equals history energy plus terminal energy to floating precision. These units refer to the first clock period. For a different input encoding or a custom network, use `encode`, `add_unsigned`, `compile_nand` and `Circuit` directly.

## Measure a small twist

~~~sh
gravity-computer balance
gravity-computer balance --clip-first
gravity-computer balance --detector-skew 0 --beam-skew -0.01
~~~

The wheel mirror is at 440 microradians and its reference at 433.436975. Exchange the two beams between detectors and reverse the subtraction. With opposing one percent detector errors the four exposures average to 13.039 voltage units, or 0.674112 V. Limiting each exposure first gives 7.821. If the error follows the beams instead, the target is −4.358. Only the first setting clears the hold threshold of 10 with the correct sign.

~~~python
from gravity_computer import balance

reading = balance(wheel_urad=440, reference_urad=433.436975)
print(reading.slots)
print(reading.target_volts, reading.correct_sign)
~~~

Angles must be within ±700 microradians. A skew is a fractional gain change on one channel and its opposite on the other. When both mirrors coincide, `correct_sign` is `None`. The return value describes a static optical measurement. It does not evolve the latch or identify the force moving the mirror.

For a simultaneous measurement, keep all four currents and multiply each difference by the other detector’s total. The low-level function accepts **radians** and returns the limited target in the same voltage units.

~~~python
from gravity_computer.handoff import cross_drive

h = cross_drive(440e-6, 433.436975e-6, powers=(0.99, 1.01))
print(f"{h:.6f}")  # 12.828787
~~~

Each power is relative to 10 µW. Pass `gains=(.9994, 1.0006, 1.0006, .9994)` and `powers=(.98, .98)` to reverse the target to −1.559888. The gains refer to wheel right, wheel left, reference right and reference left in order.

## Sample the two halves at different times

~~~sh
gravity-computer sample --single
gravity-computer sample
gravity-computer sample --skew-us 100 --frequency-hz 100.75 --exposure-us 90 --json
~~~

The two beam powers oscillate oppositely at 100 Hz. Their mean is the calibrated power. At a 100 µs channel delay, one point exposure gives −2.303923 units. Averaging two raw exposures 5 ms apart before multiplication gives 12.830070. The phase origin puts the wheel power at a falling zero of its ripple midway between the latest pair of exposure centers.

~~~python
from gravity_computer import sample

print(sample(440, 440, paired=False))  # false reading near -15.133
print(sample(440, 440))                # zero within roundoff
~~~

Mirror angles are in microradians. A finite exposure integrates a uniform shutter ending at the specified sample time on the right and earlier by the skew on the left. Use `speed_urad_s` for a common angular speed, `spacing_ms` for the two-exposure spacing and `weight` for the late fraction. Angles are specified at time zero. The result is the instantaneous target before electrical tracking.

## Bound the effect of arbitrary flicker

~~~sh
gravity-computer shutter
gravity-computer shutter --skew-us 0.8 --width-us 2000 --extra-tv 0.00008 --json
~~~

Each beam may vary independently within 2% of nominal. The two halves of one detector receive the same illumination through shifted rectangular shutters. The largest fractional deviation of either half from the pair mean is 8.163199 ppm for 0.8 µs skew. The second command allows 0.00008 additional total variation distance between normalized kernels, giving 9.795822 ppm. This is a power imbalance before residual gains. The corresponding voltage depends on the mirror angles.

~~~python
from gravity_computer import shutter, optimal_mismatch

print(shutter(100))             # 100 µs skew, about 1019 ppm
print(optimal_mismatch(2500))   # 8.081083 ppm with an optimal taper
~~~

The optimum assumes one common exposure shape displaced by at most one bin, with an even number of bins across the exposure. Use ripple as a fraction, such as 0.02. These estimates alone do not constrain photon noise.

## Ask which waves arrive

~~~sh
gravity-computer wave
gravity-computer wave --length-m 1e13
gravity-computer wave --clock-error-s 0.0001 --json
~~~

~~~python
from gravity_computer import wave

trial = wave(seed=0.68, length_m=3e10)
print(trial.overlap, trial.phase_rad)
print(trial.child_magnitudes, trial.inputs_in_band)
print(trial.output_magnitudes)
~~~

Each child looks for a prescribed 900 Hz pulse on a disk of radius 3.79 million kilometres. The default observation lasts about 28.29 seconds. The two input magnitudes are 0.678880 and 0.679592, both within [0.646, 0.714]. Extend the flight to 10¹³ m. The overlap magnitude falls from 0.999820 to 0.233596. The longer path lets different parts of the wave accumulate different phases. Even a short flight can give the wrong phase if the receiver clock is late.

Use metres for `length_m` and `radius_m`, seconds for `half_time_s` and `clock_error_s`. The seed is a real amplitude in the input band. The four output magnitudes are grouped by child. The calculation uses only the desired projections as inputs to a conditional Hamiltonian. It omits the other beams, whose contribution is bounded separately in the paper. The pump calculation below derives a different response in a weak interaction.

Two quadratures evaluate the overlap. The SDK doubles the node count from 24 up to 192. It reports the larger of the refinement change and the difference between formulations. Agreement within 10⁻⁹ is a diagnostic, without a rigorous error guarantee. A `ValueError` indicates invalid parameters or a window outside the selected grid range. An `ArithmeticError` signals failed convergence. Use `gravity_computer.packet_link.overlap` for an independent refinement study.

## Follow the shape that emerges from a crossing

~~~sh
gravity-computer packet 111 --fixed
gravity-computer packet 11212 --json
~~~

Each digit chooses one of two outgoing arms. Start with a round Gaussian of unit width. Its selected field becomes the next input. The default alternates the two pairs of receiver rolls by depth. With fixed rolls the first command gives a narrowest width of 1/√7 pump radii.

~~~python
from gravity_computer import packet

for change in (False, True):
    p = packet("1"*64, alternate=change)
    print(f"{p.widths[-1]:.6f}", f"{p.log_norm_ratio:.6f}")
# 0.088045 -17.024595
# 0.343393 -25.680245
~~~

The principal widths are ordered from widest to narrowest. The overlap is with the original round profile after normalizing both. The natural log of the cumulative L² norm ratio excludes the scalar carrier coupling. In this example keeping the pulse wider actually increases the loss.

For a custom real positive definite precision matrix K use `gravity_computer.shape.select(K, arm, roll=t)` with t the tangent of half the roll angle. The returned precision is in the next cell’s frame. The module also provides `pair_norm(cosine)` for two selection lines in one frame and `coupling(frequency_hz, radius_m, shared, local)` for the weak carrier multiplier using complex pump coefficients. These functions assume freely translated envelopes, synchronized centers and no depletion or diffraction.

## Bound both loaded receivers

~~~sh
gravity-computer budget --json
gravity-computer budget --energy-j 1e60
~~~

The budget command applies to sixteen coupled waves on straight rays. Initially nine pumps and one data field are occupied. Each incident envelope must fit in an angular wavevector ball of radius π divided by `scale_m`. The energy ceiling in joules applies to each field separately. The defaults are 4.77 × 10¹⁸ J, 900 Hz and 10⁹ m. Each of the two links has a norm ceiling of about 2.80 × 10⁻³⁷ times the incident data norm. Each of the four terminals has a ceiling of about 7.84 × 10⁻⁷⁴. These are amplitude ratios.

~~~python
from gravity_computer import from_energy, transfer_bound
from gravity_computer.budget import evolve

print(from_energy(4.77e18, 900, 1e9))
print(transfer_bound(1/280).terminal)  # 252/650183 within roundoff
action, drift = evolve(.0005, nodes=32, steps=28)
print(action[[3, 5, 8, 10, 13, 15]]**.5, drift)
~~~

The bound uses dimensionless strength μ = k W M² / 2, where M controls the largest entrance norm on the specified points, lines, planes and volume. The default roll tangents are −1 and −5/3. The `--standard` option uses 3 and 1. Above the respective limits of 1/280 and 1/1792 both ratios are `None` in Python or `null` in JSON. An inconclusive estimate does not predict amplification.

The periodic simulation needs the transport extra. Its argument β = k W |h|² / 2 uses the Gaussian peak h, so μ = π^(3/2) β for equal incident peaks. It has no entrance cutoff. The returned actions are relative to the original shared pump. The example reads the two links followed by the four terminals. Compare `load=False`, `seed=0.` and `exchange=False` separately. These dimensionless stress tests omit metric backreaction.

## Follow the difference between two symbols

~~~sh
gravity-computer tree --json
gravity-computer tree --depth 64 --energy-j 4.77e18 --frequency-hz 900 --radius .001
~~~

Change one incident pulse and leave every other channel untouched. In a flat wave model with cubic sources, tree bounds the outgoing difference relative to the input difference. The norm weights both frequency signs by angular wavenumber. Depth is the shortest directed path from the changed channel. Include edges through shared pumps. The joint bound uses at most two to the power of depth separate receivers.

The default example gives 2.4378 × 10⁻⁵⁵ per terminal at depth two. Each initial packet has positive frequency and fits in a wavevector ball of radius 0.001 times the central angular wavenumber. The energy limit applies per channel. The sum of absolute coefficient bounds may reach 14 per equation and 6 on the data row, with no data term feeding itself there.

~~~python
from gravity_computer import separation, wave_tree
from gravity_computer.diffraction import propagate

print(separation(1/112, 2).per_channel)  # 14/51 within roundoff
print(wave_tree(4.77e18, 900, .001, 64).log10_per_channel)
norm, negative, strength, drift, balance = propagate(nodes=24, steps=96)
print(norm[[3, 5, 8, 10, 13, 15]], negative[3], drift, balance)
~~~

For direct use, strength is k²M²/4 with M the largest initial norm in either trial. Above 1/112 all ceilings are null. A positive ceiling can round to zero at great depth. Read the base-ten logarithm in that case. Zero strength has no finite logarithm.

The simulation uses the transport extra. It evolves sixteen coupled fields at kW=6 with peak 0.004 and Gaussian profiles on a periodic envelope grid. Its normalization is the initial shared pump. The last two values track total signed charge and the data minus links plus terminals balance. Compare seed=0 and load=False. This finite simulation has different initial conditions from the frequency-limited energy example.

## Pay for both crossings

~~~sh
gravity-computer crossings --json
gravity-computer crossings --pump-j 2.862e19 --frequency-hz 900 --radius 0.0001
~~~

One input and two shared pumps generate a field that interacts with two local pumps at each of two receivers. The pump energy is the combined budget in joules for all six pumps. The incident data energy is separate. Each input fits a spatial wavevector ball of the given fractional radius. The calculation uses fixed directions, arbitrary polarizations and the complete signed fifth-order vacuum response in each selected band. It includes propagation while the source is still active.

~~~python
from gravity_computer import crossings

b = crossings(2.862e19)
print(b.coefficient, b.levels)  # 0.369234493875 within roundoff, 20
print(b.smaller_gain, b.unity_j)
~~~

At 900 Hz and radius 0.001 at least one amplitude gain is below 2.357 × 10⁻⁶³. The levels count time subdivisions along one path of the proof. They have no hardware cost. A budget of at least 5.895 × 10⁵⁰ J would be necessary for both selected coefficients to reach unity. This extrapolation gives no sufficient operating energy. The SDK accepts positive frequencies, nonnegative energy and radii from 10⁻⁷⁵ through 0.001, subject to floating-point range.

## Check the final read window

~~~sh
gravity-computer read
gravity-computer read --skew-us 3 --pointing-nrad 97.23 --json
~~~

~~~python
from gravity_computer import read_margin

print(read_margin())       # 10.415396 rounded to six places
print(read_margin(3))      # 9.869672, inconclusive
~~~

The result is a lower bound in units of 51.7 mV. Ten is the threshold. The calculation assumes the seven-wheel model at 300 K, a mechanical speed guard of 5 µrad/s, synchronized 2 ms exposures, arbitrary ±2% flicker and the ideal counting and electronics allowances. The default pointing tolerance is 97.23 nrad per spot. Each may move anywhere within its own allowance. Use absolute skew up to 100 µs and pointing between zero and 3000 nrad. A low bound leaves the actual outcome unknown. The simulation of timed bursts at 100 µs misses 28 of 80 writes.

## Plan repeated additions

~~~sh
gravity-computer line --words 2 --json
gravity-computer line --width 8 --skew-us 3
~~~

~~~python
from gravity_computer import line_budget

run = line_budget(width=4, words=2)
print(run.wheels, run.writes, run.slots)    # 35 424 2031808
print(round(run.hours, 3), run.sufficient)  # 117.764 True
~~~

Each digit uses 53 writes. Each write needs 4,792 timed exposures per channel. The [line model](docs/Line.md) includes a spherical reference above each wheel, simultaneous yaw, one equilibrium start at 300 K and externally loaded operands. At four bits the frame inertia including orbital motion is 1000 kg m². The continuous light estimate assumes two 10 µW probes per site. The signed level uses the same parameters as read. A sufficient level means the voltage bound reaches ten on the specified events. The guard risk bounds only thermal and counting excursions under the model assumptions. At 3 µs skew the level is inconclusive even if that probability is tiny.

Use 4 to 10⁶ bits and 1 to 10¹² words for arithmetic estimates. Large values illustrate scaling of the formulas. Rigidity, Newtonian propagation, retention and control of drift need physical justification even at four bits. To inspect a computed sum and its history use the [recorded trials](results/line.txt) in the source archive.

## Distinguish deflection from energy transfer

~~~sh
gravity-computer forward
gravity-computer forward --radius 0.001 --pump-j 2.862e19 --json
~~~

~~~python
from gravity_computer import forward_bound

b = forward_bound()
print(b.relative_energy, b.smaller_gain, b.unity_j)
~~~

The [forward estimate](docs/Transfer.md) uses one pump and one counterpropagating probe. At 900 Hz and fractional wavevector radius 0.002 the pump budget of 2.862 × 10¹⁹ J gives an interference ceiling of 1.447 × 10⁻³⁴ of incident probe energy. The smaller amplitude gain into two disjoint empty channels is below 3.995 × 10⁻²⁹. A great circle must separate both patches from the probe. Halving the radius divides the energy ceiling by four. The unity threshold of at least 7.164 × 10⁴⁷ J is necessary for both selected cubic responses to reach the incident norm. It gives no operating point. Use nonnegative pump joules, positive frequency in Hz and a radius in (0, 0.002] within floating-point range.

The input can also modulate the pump. In that case count **both beams** in the energy ceiling for each word. The following ratios compare the smaller output difference with the combined input difference, measured in the square root of free energy. Use the same empty patches and separating circle for both words.

~~~python
from gravity_computer import forward_symbols

print(forward_symbols(2.862e19))             # fixed probe, below 3.995 × 10⁻²⁹
print(forward_symbols(2.862e19, both=True))  # both vary, below 4.613 × 10⁻²⁹
~~~

## Measure a mechanical leak

~~~sh
gravity-computer dither --json
gravity-computer dither --stiffness 1e-5 --damping 0.02 --frequency-hz 0.005
~~~

~~~python
from gravity_computer import dither

r = dither()
print(r.plate_urad, r.leakage_nrad)  # about 1.13348 and 0.087022
print(dither(rate=1).phase_rad)      # None because the difference vanishes
~~~

Drive the middle of seven [linked mounts](docs/Mounts.md) sinusoidally with gravity disabled in the equations. The next mount turns. Subtracting its reference leaves a small differential twist because the reference suspension has a slightly different rate. The default peak command is π/8 rad at 5 mHz and the reference rate is 1.0001 times the wheel rate. The 0.1 N m/rad ground spring has critical damping. Neighbor springs have 5% of that stiffness. The soft setting above gives 90.8774 nrad of leakage. Phase is relative to the motor command. A single harmonic does not bound a clock transition.

The calculator accepts 0 to 10 Hz, ground stiffness 10⁻⁸ to 10 N m/rad, damping ratio 0.001 to 5, reference rate 0.1 to 2 and peak command 0 to 0.4 rad. With the numerical libraries, use gravity_computer.mounts.mounted_bath for the full drift, covariances and input matrix of up to 128 stations. Its ground frequency and link stiffness are dimensionless. The [experiment](experiments/mounts.py) couples those equations to gravity and optical feedback.

## Move a gravitational pump

~~~sh
gravity-computer bright
gravity-computer bright --shift-m 3e8 --json
~~~

~~~python
from gravity_computer import bright

b = bright(shift_m=3e7)
print(b.scaled_shift, b.probe_ratio, b.signal_ratio)
~~~

Send the same gravitational probe twice, shifting only the pump. Two orthogonal receivers may overlap the incident field. At 900 Hz, fractional radius 0.002 and 1.431 × 10¹⁹ J per beam, the 30,000 km shift is about 1.132 inverse widths. For the selected cubic term the smaller change is below 1.434 × 10⁻²⁹ of the probe norm and 1.248 × 10⁻²⁸ of the distance between the incident pump states. The [second estimate](docs/Bright.md#now-pay-for-the-actual-signal) is useful when a weak input steers a strong probe. These are upper bounds, with zero returned for zero shift as a convention. Use a nonnegative distance in metres, positive beam energies and frequency, and a fractional radius in (0, 0.002] within floating-point range.

## Save a reproducible measurement

Every CLI command above accepts `--json`. The record has four keys, `version`, `experiment`, `parameters` and `result`. The wave result includes resolved physical dimensions even when optional arguments are omitted. The addition record is a summary. Use the Python API for the full reversible trace. A completed experiment outside the signal band exits normally, so check `inputs_in_band` in automated work. Invalid requests exit with status 2.

The [research repository](https://github.com/amazedsaint/gravity-computer) contains the physical derivations, paper, raw numerical records, hardware controls and full verification commands. The wheel contains the Python package. Use the source archive for the complete experiments and proofs.

## Match a result to the research record

Read the version in the JSON output or run the version command. The matching release supplies a source identifier and checksums alongside the wheel. Download all the named release assets together and run the following in their directory.

~~~sh
cat SOURCE.txt
sha256sum -c SHA256SUMS.txt
~~~

The source identifier records the exact Git commit. Keep it with the JSON record if you change the hardware assumptions or compare trajectories across machines. The checksums cover the named files uploaded with the release. GitHub also creates source archives automatically, which can use a different directory layout.

## Level a row of wheels

~~~sh
gravity-computer leveling --json
gravity-computer leveling --tilt-urad 5
gravity-computer leveling --tilt-urad 60 --common-trim
~~~

~~~python
from gravity_computer import leveling

b = leveling(shift_um=2, tilt_urad=3, swap_mg=1)
assert b.within_allowance
print(b.weight_pnm, b.remaining_pnm)  # 5.884 and 3.9725
~~~

The [seven-station model](docs/Leveling.md) allows each pin to be displaced by a vector of length at most 2 µm. Limit each station's total rotation after settling to 3 µrad. Transfer up to 1 mg between opposite tips on each wheel. The calculation rounds each error up to 0.001 pN m and includes the coaxial ballast field. Compare the remaining allowance with all other wheel disturbances during sensing. At 5 µrad the calculation is inconclusive. A negative reserve alone cannot tell you whether a write fails.

The two geometry inputs range from 0 to 1000 and the transferred mass from 0 to 100 mg. The model assumes standard gravity, static axes and calibrated local springs. Changes in bearing reaction, acceleration and optical alignment require separate measurements.

Use `leveling(tilt_urad=60, common_trim=True)` only if the whole nominal rail rotates about the transverse axis and the imbalance points along that axis at neutral. The [fixed spring setting](docs/Leveling.md#can-a-fixed-spring-adjustment-rescue-the-bit) cancels the neutral weight torque. The remaining wheel margin is 1.2765 pN m. The mount must still carry the reaction. Its margin is 78.193 pN m under the 200 pN m allowance for this configuration. Calibration and drift must fit these margins. The calculation assumes a passive setting held through reset.

## Narrow the receiver

~~~sh
gravity-computer passband
gravity-computer passband --seconds 3600
~~~

~~~python
from gravity_computer import passband

b = passband(seconds=1, frequency_hz=900, radius=.002,
             pump_j=1.431e19, probe_j=1.431e19)
print(b.first_null_hz, b.energy_j)  # 1 Hz and about 1.95548e-12 J
assert b.relative_energy == min(b.smooth_ratio, b.variation_ratio)
~~~

The [filter](docs/Passband.md) averages the demodulated wave over the specified seconds. Its first zero lies 1/seconds Hz from the carrier. Integrate the flux of the filtered pulse over the full record, including the tail. The energy interference from one cubic vacuum channel is below 1.367 × 10⁻³¹ of incident probe energy for a one-second average and below 6.721 × 10⁻²⁹ for any duration at these beam settings. The two estimates use the steepest filter slope and the sum of all rises and falls. Both use total incident probe energy as denominator. This is a calculation of an upper bound, with floating-point rounding. Inputs must be finite and positive, with fractional radius at most 0.002 and representable intermediate results.

## Shake the upper clamp

A fiber supports the weight of a wheel and lets it twist. It also lets the wheel swing. The [suspension calculation](docs/Suspension.md) follows the hub and the tilt of a lower counterweight when the clamp moves sinusoidally across the heavy side of the wheel.

~~~sh
gravity-computer suspension --json
gravity-computer suspension --frequency-hz 1 --diameter-um 161
~~~

~~~python
from gravity_computer import suspension

s = suspension(frequency_hz=1.44113, base_nm=1, decay_per_s=.1,
               diameter_um=150, swap_mg=1)
print(s.low_hz, s.high_hz, s.hub_nm, s.dipole_pnm)
assert suspension(swap_mg=0).dipole_pnm == 0
~~~

The undamped poles are near 0.550844 and 1.441129 Hz. The default drive gives 86.13 nm of absolute hub motion and 1.66633 pN m of yaw torque. These amplitudes assume mass-proportional damping relative to the base. A zero frequency drive carries the hub along with no rocking. The static lean is a magnitude. The yaw estimate uses a separate critical torsion response.

Use 0–10 Hz, 0–1000 nm of drive, 0.001–2 per second of damping, 120–200 µm diameter and 0–10 mg moved between opposite tips. The fiber length adjusts to keep the torsion constant fixed. Clearance in mm is measured before fitting the clamp. At 161 µm even this bare clearance is negative. A computed response can describe an assembly that would not fit. Check the stress in MPa separately.

## Time a finite window

A timing reference must track the shift of each direction in the probe. The [arrival model](docs/Arrival.md) uses four early intensity crossings with uniform slope over circular patches. Enter offsets in ns, starting at the center, then at azimuths 0°, 120° and 240° on the 1 mrad ring.

~~~sh
gravity-computer pilots --delays-ns 1 2 3 4
gravity-computer pilots --angle-mrad .8 --azimuth-deg 35 --patch-mrad .1 --json
~~~

~~~python
from gravity_computer import pilot_clock

c = pilot_clock(angle_mrad=1, azimuth_deg=60, patch_mrad=.1)
print(c.weights, c.gain, c.delay([1, 2, 3, 4]))
assert abs(c.delay([5]*4) - 5) < 1e-12
~~~

Python returns the shift in the units supplied. Here it is 1.99 ns. The sum of absolute weights bounds the error multiplier by 1.671 throughout the field. Use target radius 0–1 mrad, any finite azimuth in degrees and patch radius 0–0.1 mrad. Zero patch size is a limiting ray. Geometrical interpolation also works within a pilot disk, where the separate energy calculation requires an unoccupied target direction. The command estimates a delay from readings. It assumes the detector can obtain them in time.

## Move a mirror

Keep the angle fixed and move the reflecting plane. The [ray calculation](docs/Moving.md) returns two detector coordinates and the signed horizontal error relative to pure yaw.

~~~sh
gravity-computer spot
gravity-computer spot --incidence-deg 0
gravity-computer spot --incidence-deg .004 --aim-y-mm 4 --aim-z-mm 30 --tilt-x-urad 2 --json
~~~

~~~python
from gravity_computer import spot

p = spot(yaw_urad=9.723, x_um=1, y_um=0,
         tilt_x_urad=0, tilt_y_urad=0, incidence_deg=45)
print(p.horizontal_nm, p.vertical_nm, p.error_nm)
assert spot(yaw_urad=0, incidence_deg=0).translation_nm == 0
~~~

The horizontal error is +1414.2 nm at 45° and −0.019446 nm at normal incidence for this 1 µm offset. Translation alone is measured against a rocked mirror at zero displacement. All axes are fixed to the mount. Positive yaw is clockwise. Tilt gives the horizontal components of the downward spindle in microradians to first order. Limits are ±1,000 µrad for each angle except incidence (±60°), and ±100 µm for each displacement. The model assumes an unobstructed plane through the hub and a 50 mm path. Specify the nominal hit relative to the hub with `aim_y_mm` (±10 mm) and `aim_z_mm` (±50 mm). Aiming 4 mm to the side and 30 mm above the hub at 0.004° with 2 µrad of x tilt gives +0.11764 nm of total horizontal error. Moving the aim changes which parts of the mirror and supports need to be clear. It traces a central ray. Use the full experiment to see the timed currents and both loaded children.

## Size a wave collector

For an angular cap, choose an array radius and the fraction of one pilot you want to collect. The [planar calculation](docs/Collector.md) bounds the spatial squared norm. It assumes a flat incident plane and integrates over the full record.

~~~sh
gravity-computer collector --json
gravity-computer collector --radius-km 100000 --patch-mrad .05 --fraction .01
~~~

~~~python
from gravity_computer import collector

q = collector(radius_km=83000, patch_mrad=.1, max_hz=900.9, fraction=.5)
print(q.fraction_upper, q.required_radius_km, q.light_time_s)
~~~

The default disk collects at most 0.614% in this model. For half the norm squared the necessary radius exceeds 883,338.61 km. The light time uses that required radius. The fraction ceiling uses the elementary area bound. The radius combines it with the sharper disk threshold at requested fractions of at least one half. These two reported bounds need not be inverses. Neither predicts detector efficiency.

Use radii from 0 through 10¹² km, angular radii from 10⁻⁶ through 10 mrad, maximum frequencies from 10⁻⁶ through 10¹² Hz and fractions from 10⁻¹² through 1. At unity the reported radius is only a lower bound. An exactly band-limited nonzero field cannot fit on a finite disk.

## Weigh the support

A fixed bracket can pull on the wheel as strongly as a neighbor. Use the [seven-station geometry](docs/Head.md) to change the mass split while keeping the total fixed.

~~~sh
gravity-computer head
gravity-computer head --imbalance 0
gravity-computer head --mass-g 500 --site 0 --yaw-urad 400 --diameter-um 147 --json
~~~

~~~python
from gravity_computer import head

p = head()
print(p.local_pnm, p.other_pnm, p.total_pnm)
assert head(imbalance=0).total_pnm == 0
~~~

The central tip ring at neutral feels −115.487 pN m with all 500 g on the positive side of each station. The calculation sums brackets only. It also reports the glass and ballast trim in mg, fiber length and available clamp height in mm, and nominal stress in MPa. Negative clamp height means overlap. Positive clearance alone cannot qualify the suspension.

Choose 0 to 600 g per station. Imbalance b ranges from −1 to 1 and allocates the fraction (1+b)/2 to the positive side. Choose station 0 through 6, yaw within ±400,000 µrad and fiber diameter from 120 to 200 µm. The simulation and the small-pose bound in the derivation use narrower conditions.

## Separate four pilots

On a small disk, waves from different directions can give very similar readings. Estimate the error cost of [fitting all four](docs/Array.md) from the complex field.

~~~sh
gravity-computer array --size .15 --json
gravity-computer array --size 1 --frequency-hz 900
~~~

~~~python
from gravity_computer import pilot_array

a = pilot_array(size=.15, frequency_hz=900)
print(a.radius_km, abs(a.center_ring) / a.self_energy)
print(a.noise_gain_upper, a.affine_gain_upper)
~~~

Size is 2π times frequency times radius times 0.0000999 divided by light speed in matching units. The default is 0.16 at 900 Hz. Use sizes from 0.1 to 2 and frequencies from 10⁻⁶ to 10¹² Hz. The example gives a radius near 79,602 km and leakage near 0.744. Self energy and the two signed overlaps are Gram entries for unit whole-plane norm. The least eigenvalue bounds the worst captured fraction from below. The amplitude and affine error gain ceilings are 85.79065902 and 136.86854445. They refer to additive field error after normalization. The affine fit requires equal coherent pilots and a known first-order phase law. A missing affine ceiling means the sufficient test was inconclusive. Neither gain measures power amplification.
