# Gravity Computer

**Can one gravitational gate drive two more gates that emit the same kind of signal?**

A line of simulated torsion balances can do this with local electrical power. Gravity carries the information between sites. A physical device has yet to pass the experiment. Whether gravitational radiation alone can perform logic, restore a signal and send it to two independent receivers remains open.

[Start with a worked example](docs/Guide.md) · [Read the paper](paper/GravityComputer.pdf) · [Research index](Research.md) · [Evidence and open problems](docs/Program.md) · [Reproduce the results](docs/Reproduction.md)

## What keeps both outputs usable?

[Try the offline experiment](examples/stability.html) · [Thermal readout](docs/Thermal.md) · [Frequency shifts](docs/Detuning.md)

In a **powered mechanical model**, all 80 loaded writes pass with thermal motion at 300 K. Removing intersite gravity spoils 36. The [continuous read bound](results/thermal_bounds.txt) assumes equilibrium baths. A bench test must measure vibration, electronics noise and drift separately.

In a **six-mode wave model**, a chosen intensity-dependent frequency shift prevents both outputs from reaching the target band together, however long the interaction lasts. Two fixed offsets restore both magnitudes across a 5% input band. A [timing test](results/detuned.txt) pushes one output out again. The shifts and pulses are prescribed. Their realization in gravity and the recovery of phase remain open.

## When the gate moves its own support

Turning a wheel pushes back on its mounting. In a [seven-wheel simulation](docs/Yaw.md), rotation of the shared frame caused 10 wrong writes out of 80. Reading each wheel against a suspended spherical reference gave 80 correct writes. Turning gravity off still spoiled 36. The model assumes a rigid frame and closely matched suspensions. The proposed bench test measures both motions.

A [wave calculation](docs/Exchange.md) finds a related problem of shared resources. Two desired interactions using a common pump force an exchange between the outputs. With unequal pumps, both amplitudes return inside a 5% band in a reduced model. Phase errors persist. Deriving this behavior for localized gravitational packets remains open.

[Compare the support readings and wave outputs](examples/reference.html) · [Mechanical data](results/yaw.txt) · [Wave data](results/exchange.txt)

## Watch a carry travel

[Download the interactive four-bit adder](examples/carry.html) and open the HTML file in a browser. It runs offline. Set A to 15, B to 0 and carry in to 1. The answer should be 16. Advance from tick 16 to 17. The wheel that finishes the first digit becomes an input to the next digit without anyone reading its value.

Now choose **Gravity off**. The display still says 16. The two copies of each sum bit disagree, and the original inputs cannot be recovered. With gravity removed, the local bias and clock force the same displayed answer for every input. This is why the experiment checks every write and the history as well as the final sum.

| Test on two four-bit numbers and one carry bit | Correct sums | Correct final records |
|---|---:|---:|
| All interactions, time-dependent simulation | 512 / 512 | 512 / 512 |
| All interactions, settled approximation in the browser | 512 / 512 | 512 / 512 |
| Remove the pull between wheels 9 and 10 after digit one, settled | 256 / 512 | 0 / 512 |
| Disable gravity, settled | 31 / 512 | 0 / 512 |
| Equalize all tip masses, settled | 31 / 512 | 0 / 512 |

The coupled simulation passed **108,544 writes**. The 35 wheels carry 70 kg of masses and span 8.5 m between end hubs. At the modeled clock rate a single addition takes 58.88 hours including preparation and clearing. Net mechanical work is about 381 µJ. Continuous 10 µW optical probes alone would consume 74.2 J. The full electrical cost is unknown.

[How the wheels add](docs/Carry.md) · [All 512 records](results/carry.csv) · [Controls and convergence](results/carry.txt) · [Discrete proofs](formal/Carry.lean)

## What each architecture establishes

| Architecture | Evidence | What would settle the next question? |
|---|---|---|
| Powered moving masses | [Seven balances](docs/Torsion.md) simulate a parent, two independently loaded children and two further loads. [Eight-tip wheels](docs/Balanced.md) provide a separate loaded half-adder and the four-bit design. | Isolate the gravitational torque with blinded mass exchanges. Repeat with both children connected. |
| Vacuum waves | [Localized interactions](docs/FinitePackets.md) generate two weak outgoing bands. [Changing the propagation axis](docs/Reversal.md) can supply one recurring input frequency. | Derive two restored outgoing packets with finite pump energy, causal access and complete energy accounting. |
| Gravity with optical readout | A [finite source and folded rays](docs/Emission.md) produce optical NAND readings in linearized gravity. An [elastic support](docs/Bar.md) can reverse the pressure response after 10 µs. | Measure the support response and derive a physical source for the next gravitational input. |
| Optical and electronic analogs | A [pumped optical model](docs/Impulse.md) drives two stages. A [feedback circuit](docs/Tabletop.md) implements the restoring curve 2f/(1+f²). | Measure gain, noise, loading and reset under independently varied inputs. This tests the transfer law only. |

The [programmable reference circuit](Research.md#try-the-programmable-circuit), [pulse adder](docs/WaveArithmetic.md), [185-site Boolean routing schedule](docs/Torsion.md#programming-routing-and-an-obstruction) and [35-wheel dynamics](docs/Carry.md) answer different questions. Only the last of these four integrates the moving masses through an entire four-bit addition.

## Why changing frequency is insufficient

Start with a 600 Hz carrier. In one four-wave geometry the next gate needs two 800 Hz inputs and two 500 Hz inputs. A [plane-wave converter](docs/Conversion.md) gives those ratios for four prepared probes and focuses their local amplitude by 12.47%. Conserved null momentum rules out direct reuse in the aligned geometry.

Tilting the axes can change which input a ray reaches. A separate [wave-action bound](docs/Action.md) survives a sequence of such changes when every stage preserves positive frequency and wave action and the pumps are identical for both input symbols. Two equally served, orthogonal output modes can each receive at most 1/√2 of the input difference in action-normalized amplitude. The bound leaves nonlinear gravitational amplification open.

[Change the angle](examples/axis_lab.html) · [Test a finite burst](examples/conversion_lab.html) · [Inspect the gain thresholds](results/action.txt) · [Explore the spectral circuit](examples/relay_lab.html)

## The first bench tests

- **With gravity** — Start with two shielded balances. Measure how the torque changes when dense inserts move inside identical shells. Vary the spacing and run sham exchanges. An [electrical imitation](docs/Controls.md) reproduces all 80 writes of a seven-site test, so a passing truth table cannot identify the force. [Try the controls](examples/controls.html).
- **With electronics** — A [two-multiplier circuit](docs/Tabletop.md) tests restoration for an estimated USD 55–145 in parts excluding instruments. The [SPICE model](examples/tabletop.cir) tests loading. No bench results are claimed.

## Run the SDK

From the repository root, use Python 3.10 or later. The first command exercises a specified reversible interaction. The numerical experiments require NumPy and SciPy. The moving-mass replay also needs a C++17 compiler.

~~~sh
python3 -m examples.add 5 3
python3 -m pip install '.[transport]'
python3 experiments/carry.py
python3 experiments/action.py
python3 experiments/bar.py
~~~

To inspect a final record without running a trajectory, use this Python example. Wheel positions are classified only at the end.

~~~python
import csv
from gravity_computer.carry import recover

with open("results/carry.csv", newline="") as stream:
    trial = next(r for r in csv.DictReader(stream)
                 if (r["a"], r["b"], r["cin"]) == ("15", "0", "1"))
print(recover(list(map(int, trial["final_labels"]))))  # (15, 0, 1, 16)
~~~

[SDK examples](Research.md#run-the-research-sdk) · [CPU verification](results/verification.txt) · [Real analysis proofs](docs/Proof.md) · [Paper source](paper/GravityComputer.tex)

## License

The code and proofs use the [MIT license](LICENSE). The paper, its source and original figures use [CC BY 4.0](paper/LICENSE.md).
