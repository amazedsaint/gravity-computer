# Gravity Computer SDK

Start with a sum. When a gate turns two bits into one, three different input pairs can give the same NAND answer. A reversible machine must keep a record somewhere. The SDK lets you inspect that record, count every pulse fed into the circuit and check the energy balance.

Two other experiments ask how a physical receiver could read such a signal. One compares the motion of two mirrors. The other measures a gravitational wave over a finite area and time. These models answer different questions. Passing all three tests does not establish that gravitational radiation can operate a reusable NAND gate.

## Install

Use Python 3.10 or newer. Download the wheel from [GitHub Releases](https://github.com/amazedsaint/gravity-computer/releases/latest). In a directory containing just that wheel, run the following in a POSIX shell.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install ./gravity_computer-*-py3-none-any.whl
gravity-computer --version
gravity-computer add 5 3
~~~

Addition needs only the standard library. To run the receiver models, install the same wheel with NumPy and SciPy.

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

Use metres for `length_m` and `radius_m`, seconds for `half_time_s` and `clock_error_s`. The seed is a real amplitude in the input band. The four output magnitudes are grouped by child. The calculation uses only the desired projections as inputs to a conditional Hamiltonian. It omits the other beams, whose contribution is bounded separately in the paper. An actual gravitational pump that selects those inputs remains an open problem.

Two quadratures evaluate the overlap. The SDK doubles the node count from 24 up to 192. It reports the larger of the refinement change and the difference between formulations. Agreement within 10⁻⁹ is a diagnostic, without a rigorous error guarantee. A `ValueError` indicates invalid parameters or a window outside the selected grid range. An `ArithmeticError` signals failed convergence. Use `gravity_computer.packet_link.overlap` for an independent refinement study.

## Save a reproducible measurement

Every experiment accepts `--json`. The record has four keys, `version`, `experiment`, `parameters` and `result`. The wave result includes resolved physical dimensions even when optional arguments are omitted. The addition record is a summary. Use the Python API for the full reversible trace. A completed experiment outside the signal band exits normally, so check `inputs_in_band` in automated work. Invalid requests exit with status 2.

The [research repository](https://github.com/amazedsaint/gravity-computer) contains the physical derivations, paper, raw numerical records, hardware controls and full verification commands. The wheel contains the Python package. Use the source archive for the complete experiments and proofs.

## Match a result to the research record

Read the version in the JSON output or run the version command. The matching release supplies a source identifier and checksums alongside the wheel. Download all the named release assets together and run the following in their directory.

~~~sh
cat SOURCE.txt
sha256sum -c SHA256SUMS.txt
~~~

The source identifier records the exact Git commit. Keep it with the JSON record if you change the hardware assumptions or compare trajectories across machines. The checksums cover the named files uploaded with the release. GitHub also creates source archives automatically, which can use a different directory layout.
