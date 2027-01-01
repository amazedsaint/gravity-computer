# Gravity Computer

**Can a gravitational wave carry a calculation from one gate to the next?**

A NAND gate returns 0 when both inputs are 1 and returns 1 otherwise. A computer needs more than a correct reading. Each answer must travel to two more gates and work as an input to both.

[Start with one example](docs/Guide.md) · [Read the paper](paper/GravityComputer.pdf) · [Explore all experiments](Research.md) · [Reproduce the results](docs/Reproduction.md)

## Can one gate send its carrier to the next?

**Yes for one input in a tilted plane-wave model.** Two gate orientations let the outgoing wave vector reach the first high-frequency slot of an identical crossing. Each crossing still needs three more inputs and a physical mechanism for emission. With alternating pulses, nearby rays stay bounded but an initially parallel bundle crosses during its second flight. A Gaussian field can diffract through the focus. With three fixed plane pumps, a finite-width beam still cannot match every momentum exactly at fixed null frequency. A separate two-direction experiment fails a causal check.

[Change the angle](examples/axis_lab.html) · [Check both routes](docs/Reversal.md) · [Build a voltage analog](docs/Tabletop.md) · [See open dependencies](docs/Program.md)

The proposed tabletop circuit tests the restoration law with two analog multipliers. Its predictions come from a circuit model. No laboratory measurements have been made.

## Can gravity change the pitch of a signal?

Imagine four beams that start at the same frequency. To drive the interaction we study, two must arrive one third higher and two must arrive one sixth lower. A passing gravitational wave can bend the beams and change the frequencies that a stationary observer measures.

**Two pulse settings give exactly those shifts in a vacuum plane-wave model.** Focusing increases the local field amplitude by 12.47%. The beams must arrive from different directions and start at different times for these settings. One output from an aligned gate carries the wrong momentum to feed any of the four paths directly.

[Open the conversion lab](examples/conversion_lab.html) · [See the measurements](docs/Conversion.md) · [Repeat the sweep on a CPU](docs/Conversion.md#with-a-cpu) · [Check the proof](docs/TransportProof.md)

Download the lab and open it in a browser. Compare a 16-cycle burst with a 64-cycle burst. The central frequency stays right in both. The longer burst drifts far enough in phase to miss the target.

## What works today?

| Question | Result | Evidence |
|---|---|---|
| Can a local vacuum interaction preserve polarization? | Yes, for a specific four-wave crossing. | [Derivation](docs/Resonance.md) and [polarization lab](examples/polarization.html) |
| Can two child gates use the same answer? | Both children pass all 4,096 sampled patterns when we supply the paths, gain and references. | [Relay lab](examples/relay_lab.html) and [tests](docs/RelayTest.md) |
| Can a changing gravitational field supply the frequencies? | Yes for four prepared probes on a prescribed background. The measured gain comes from concentrating the field. | [Frequency and timing](docs/ConversionProof.md) and [detector response](docs/SpinTransport.md) |
| Has a finite gravitational system delivered two reusable answers? | This remains open. The localized tests can read NAND but fail the reuse test. | [Receiver evidence](docs/PairVerdict.md) and [amplification limits](docs/Bridge.md) |
| Is there a mathematical example of restoration? | Yes in a reversible reference model and in specified optical field equations. | [Circuit](Research.md#try-the-programmable-circuit) and [optical proof](docs/Proof.md) |

The [comparison with the December 31 OpenAI manuscripts](docs/Sources.md) explains how their internal restoration rules relate to the different task of delivering a field to another gate.

## Run the SDK

From the source directory, try the reversible circuit with Python 3.10 or later.

~~~sh
python3 -m examples.add 5 3
~~~

The circuit adds 5 and 3 using 53 NAND gates. To measure frequency conversion, install the numerical dependencies with `python3 -m pip install '.[transport]'` and run the following in Python.

~~~python
from gravity_computer.transport import CONTROLS, propagate, score

wave = propagate(*CONTROLS[0], steps=1024)
print(wave.ratio)             # [1.33333333 0.83333333]
print(round(wave.gain, 5))    # 1.12468
for cycles in (16, 32, 64):
    errors = score(wave, wave, cycles)
    print(cycles, f"{max(errors):.2%}")
~~~

The worst errors are 0.38%, 1.48% and 5.87%. The reference includes the predicted focusing gain. Comparing to an unchanged unit amplitude gives over 12% error even at 16 cycles.

[SDK and circuit examples](Research.md#run-the-research-sdk) · [Proof reports](results/verification.txt) · [Real analysis proofs](results/optical_proof.txt) · [Paper source](paper/GravityComputer.tex)

## License

The code and proofs use the [MIT license](LICENSE). The paper, its source and original figures use [CC BY 4.0](paper/LICENSE.md).
