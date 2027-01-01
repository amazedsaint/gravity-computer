# Gravity Computer

OpenAI's [*Vacuum gravitational collapse I*][source] asks whether gravity can produce a singularity that a distant observer can see. The authors report a construction using incoming gravitational radiation in vacuum. Inside it, groups of narrow spectral peaks carry bits. A fixed program helps regenerate those peaks as the collapse proceeds.

One piece of their [restoration rule][restore] is easy to try on a calculator.

```math
\phi(z)=\frac{4|z|^4-|z|^{16}}{3}.
```

Put in 0 and you get 0. Put in 1 and you get 1. The slope vanishes at both values, so a small amplitude error shrinks to second order. The manuscript uses this idea with internal copies of spectral data. It leaves a practical question.

**Can one collision of gravitational waves send two clean answers into two more copies of the same gate, while the information about the inputs escapes in other radiation?**

**This layout fails.** For input 10 each child needs a negative pulse. Both received a positive one in the tilted collision. A separate weak-signal calculation explains why rotating the right packet or shrinking the receiver cannot repair it under the assumptions below. Whether a different gravity-only gate can work remains open.

The runnable computer below uses an explicitly specified interaction between wave modes. Its successful arithmetic and the vacuum experiments test different claims. The arguments here stand independently of the manuscript's cosmic censorship claim.

[Research paper](paper/GravityComputer.pdf) · [3D results](#a-localized-collision-in-three-dimensions) · [Worked circuits](examples/README.md) · [Nonlinear run](results/nonlinear.txt) · [Reproduce](docs/Reproduction.md)

## Try it

From the repository root, use Python 3.10 or later. These commands need only the standard library.

```bash
python3 -m examples.add 5 3
python3 -m examples.cascade
python3 -m examples.half_adder
python3 -m examples.scaling
python3 -m unittest discover -s tests -v
```

The first program computes `101 + 011 = 1000`. It uses 53 NAND gates and charges for 42 input pulses, including repeated launches. The next program tries all 16 ways to supply a gate and its two children. Each child receives the actual pair of amplitudes from its parent. The simulator never reads a bit to reconstruct an internal wire.

```python
from gravity_computer import cascade, encode, nand

a = encode(1, gain=0.93, leak=-0.02)
b = encode(0)
root = nand(a, b, k=8)
print(root.left.read(), root.right.read())   # 1 1
print(root.reverse())                       # recover both signed input pairs

run = cascade(a, b, encode(1), encode(0), k=8)
print(run.read("left"), run.read("right"))   # 0 1
print(run.audit())                          # 2.1153 in, 2.0528 history, 0.0625 out
assert run.recover()["a"].close_to(a)
```

Here the parent computes NAND of 1 and 0. Both children receive 1. The left child also gets 1, so its answer is 0. The right child also gets 0, so its answer is 1. The children each have a spare output. The energy total includes both.

## Where does the past go?

For bits $`a,b`$, NAND gives $`y=1-ab`$. Three different histories give the same answer.

| Inputs | Left copy | Right copy | One possible record |
|---|---:|---:|---|
| 00 | 1 | 1 | A |
| 01 | 1 | 1 | B |
| 10 | 1 | 1 | C |
| 11 | 0 | 0 | A |

If the full evolution is reversible, the identical copies cannot tell us which of the first three rows happened. At least three distinguishable record states are necessary. The table proves three suffice given the answer. One extra binary digit cannot do it. The simulator keeps more information so that it can also recover small analog errors.

## How the programmable gate works

Use two amplitudes per bit, $`0=(1,0)`$ and $`1=(0,1)`$. Zero has its own pulse. A wave with both amplitudes zero lies outside the code.

A [direct spectral example](docs/Spectral.md) takes $`m_{ij}=|a_i|^8|b_j|^8`$. On clean inputs exactly one of these four products is one. Put $`\phi(m_{11})`$ on the zero rail and $`\phi(m_{00}+m_{01}+m_{10})`$ on the one rail. The four restored products identify the history. This computes NAND, but with equal weights the two copies and the recorded input cost three units for two supplied. Run `python3 -m examples.spectral` to see how the restoring polynomial controls noise.

The [programmable gate](gravity_computer/core.py) changes the rule to balance energy explicitly. Write $`h=(a_0,a_1,b_0,b_1)`$ and $`E=\lVert h\rVert^2`$. Form two weights

```math
\begin{aligned}
B_0&=a_1^2 b_1^2,\\[2pt]
B_1&=a_0^2 b_0^2+a_0^2 b_1^2+a_1^2 b_0^2.
\end{aligned}
```

The first counts the one pair that makes NAND zero. The other counts every way to make it one. Send the normalized direction to both children. Route the remainder into a separate record.

```math
o_L=o_R=\frac{B}{\lVert B\rVert},\qquad
G=\sqrt{1-\frac{2}{kE}}\,h.
```

Here $`k`$ is the compression factor. In this model a pulse with the same normalized amplitude lasts $`1/k`$ as long at the next level, so it costs $`1/k`$ as much. Assume nonzero operands, positive summed amplitude and $`E\gt 2/k`$. The balance and inverse are exact.

```math
E=\lVert G\rVert^2+\frac{2}{k},\qquad h=G\sqrt{1+\frac{2}{k\lVert G\rVert^2}}.
```

For ideal inputs at $`k=8`$, two units enter. Each child receives $`1/8`$ and the record takes $`7/4`$. Reversal uses that record. The children have no access to it.

**Restoration.** Let each active amplitude lie between 0.9 and 1.1 and the inactive one have magnitude at most 0.05. The unwanted power fraction relative to the wanted rail is at most $`r=(0.05/0.9)^2=1/324`$. The wrong output weight divided by the right one is at most $`2r+r^2\lt 1/160`$. After normalization, each output is within $`1/160`$ of the ideal vector. It qualifies as the next input.

The [flow experiment](experiments/modal/modes.py) implements the map using a real differential equation with a complex Hamiltonian extension. For the symmetric output mode $`s`$ starting empty,

```math
\begin{aligned}
\dot s&=\sqrt{2/k}\,\frac{B}{\lVert B\rVert},\\[2pt]
\dot h&=-h\,\frac{s\cdot\dot s}{\lVert h\rVert^2}.
\end{aligned}
```

The two derivatives cancel in $`d(\lVert h\rVert^2+\lVert s\rVert^2)/dt`$. The input direction remains fixed and one unit of time gives the gate above. This interaction is an explicit assumption. A derivation from Einstein's equations is missing.

## Can we keep computing with a finite supply?

At each level every gate has two outputs. Each child also needs one new operand. With ideal pulses, a full tree through level $`d`$, counting the root as level zero, costs

```math
E_d=2+\sum_{j=1}^d(2/k)^j \longrightarrow 2+\frac{2}{k-2}\quad(k>2).
```

At $`k=2`$ the price grows by one per level. At $`k=8`$ it approaches $`7/3`$. The [numerical replay](experiments/modal/tree.cu) integrated 131,071 gates over 17 levels for each of $`k=4,8,16,64`$. All gates passed at all tested step counts. At 64 integration steps per gate the worst output error was below 0.003077.

A second complication appears in real programs. A NAND reverses order in both inputs. If all variables arrive together and every wire takes exactly one step per gate, every even layer is monotone and every odd layer is antitone. XOR goes $`0,1,0`$ along $`00,10,11`$. It needs another timing option. Our [compiler](gravity_computer/programs.py) charges for later copies of the inputs.

For example, set $`t=\mathrm{NAND}(a,b)`$. Use one copy of $`t`$ with $`a`$ and one with $`b`$. NAND those results together to get XOR. A half adder recomputes $`t`$ and feeds both copies to another gate to obtain carry at the same time as the sum. The six-gate half adder costs $`2+4/k`$.

| Adder width | NANDs | Paid pulses | Ideal energy supplied at $`k=8`$ | Energy per answer port |
|---|---:|---:|---:|---:|
| 2 bits | 23 | 18 | 2.817383 | $`3.81\times10^{-6}`$ |
| 8 bits | 413 | 342 | 2.902494 | $`5.55\times10^{-17}`$ |
| 32 bits | 7,013 | 5,958 | 2.902494 | $`2.49\times10^{-60}`$ |

The [adder derivation](examples/README.md#why-the-energy-curve-flattens) shows why the cost flattens. This schedule uses $`7n^2-5n+5`$ gates for $`n\ge2`$ and each answer costs $`k^{-(2n+2)}`$. Every fixed positive detection threshold eventually loses the answer. Timing and routing are assumed. The energy calculation supplies no method to read an infinite computation.

## A localized collision in three dimensions

Imagine two balls containing gravitational waves. Each bit reverses the sign of one wave. The four possible messages have exactly the same total mass. They differ in phase. The waves initially occupy two separate regions. Their gravitational field extends beyond the balls.

The [constraint calculation](docs/Constraints.md) constructs matter-free initial data. With two compact transverse, trace-free tensors and signs $`a,b\in\{-1,1\}`$ the equations reduce to

```math
\begin{aligned}
P&=\varepsilon(aT_L+bT_R),\\[2pt]
\gamma&=\psi^4 I,\qquad K=\psi^{-2}P,\\[2pt]
\Delta\psi&=-|P|^2\psi^{-7}/8,\qquad \psi\to1 .
\end{aligned}
```

Because the balls do not overlap, changing a sign leaves $`|P|^2`$ unchanged. The equation for the spatial metric is identical in all four cases. At unit launch amplitude we estimate an ADM mass of 0.000622076 in geometric units. The finite-mass argument is analytic. The decimal is numerical.

**First experiment.** Put the balls on the x axis and the two receiving regions on the y axis. Reflect the entire arrangement through the plane of the page. In the symmetric layout this reverses both input waves and both readings. Inputs 01 and 10 must then give opposite readings. NAND needs both to give the same nonzero answer. This particular gate fails even if gravity is strongly nonlinear.

**Second experiment.** Tilt one wave. Now the reflection argument no longer applies. To see whether the waves actually interact, measure the part of a receiver's signal that requires both inputs.

```math
M=\frac{p_{00}-p_{01}-p_{10}+p_{11}}{4}.
```

Any sum of two independently propagated signals gives zero. A restored signed NAND needs $`M=\varepsilon/2`$. The [3D calculation](docs/Interaction.md) integrates the first nonlinear contribution to this quantity using the vacuum equations. It tests each complete signed template with a projection. This is one necessary condition for a child to accept the wave.

| Compression | Left interaction coefficient | Right interaction coefficient |
|---|---:|---:|
| 1× | −2.14e−5 | −1.21e−5 |
| 2× | −2.39e−5 | −7.96e−5 |
| 8× | −2.86e−7 | −1.09e−6 |
| 16× | −1.90e−8 | −7.26e−8 |
| 32× | −1.20e−9 | −4.61e−9 |

Multiply these coefficients by $`\varepsilon^2`$ for the quadratic contribution. At 8× compression with $`\varepsilon=0.1`$, the larger magnitude is about $`1.09\times10^{-8}`$. The target is 0.05. Higher orders have no certified error bound here. We have not run two gravitational child gates on these readings.

**Why does compression hurt?** Each input shape is a third derivative of a smooth compact pulse. It ignores a background that is constant, linear or quadratic in space. Three integrations by parts give an exact bound on how much a fixed smooth field can resemble a smaller copy.

```math
|p|\le \frac{I}{N}\frac{D_3}{k^4}.
```

Here $`N`$ is the squared norm of the unit template, $`I`$ is the integral of its scalar seed, and $`D_3`$ bounds the corresponding third spatial derivative of the field in the receiving ball. Doubling compression raises the required derivative scale by a factor of 16. A collapse that generates increasingly fine structure could evade a fixed derivative budget.

Run the [two geometries](experiments/localized/constraints.py) with `python3 experiments/localized/constraints.py`. The [interaction instructions](docs/Interaction.md#how-to-reproduce-the-integration) build the numerical kernel. The full suite runs both automatically.

### What happens when the waves collide?

For input **10**, the answer should be **1**. In this experiment that means a negative wave. On our finest mesh, both receivers got the wrong sign at both sizes.

| Width | Required | Lower port | Upper port |
|---|---:|---:|---:|
| 1 | −1 | +0.01539 | +0.02662 |
| 1/2 | −1 | +0.00557 | +0.00959 |

We ran 48 row evolutions of the nonlinear harmonic equations, measuring 192 signed projections. We checked the update against an exact curved spacetime, enlarged the box and used an adaptive fine grid. At unit amplitude and width the two mixed responses on the finest grid were about −0.000020 and −0.0000074. The target is +0.5. The large deficit is much clearer than the precise value of a tiny mixed term. See the [all-row results and controls](docs/Collision.md) and [equations](docs/Harmonic.md).

**Can we fix the sign by turning one packet or making the receiver smaller?** Keep the left axis and both detectors along $`z`$, the readout at harmonic time $`9/4`$ and the centers fixed. Let $`e`$ be any fixed unit axis for the right packet. At either port, for every $`0\lt\lambda\le1`$, the first variation obeys

```math
\lim_{\varepsilon\to0^+}\frac{p_{10}}{\varepsilon}
\ge \frac{\lambda^4}{25}\big(1-(e\cdot z)^2\big).
```

A fixed nonparallel tilt makes the right side positive. The [local energy estimate](docs/Harmonic.md#why-these-seeds-meet-the-regularity-condition) bounds the projection error for this launch family by $`O(\varepsilon^2\lambda^4)`$ uniformly over widths. One sufficiently weak launch regime therefore fails at **every smaller width**, even if the width depends on the amplitude. Parallel axes fail by reflection. There is no numerical cutoff for that regime here. Changing the clock or both axes gives a different question.

The [interval calculation](experiments/localized/all_widths.py) splits the range of widths into two pieces and checks four polynomials. On each piece their values are weighted averages of positive numbers. The [Lean file](formal/Sign.lean) checks the signs of all 106 exported coefficients using integer arithmetic. Run `python3 tools/sign_certificate.py` to compare those inputs with a fresh exact calculation. The derivation of the polynomials is a [written proof](docs/Harmonic.md).

### Can an accelerating chain have finite cost?

For an observer who tests the magnetic part $`H`$ of the Weyl curvature, halving the width doubles a lower bound on the integral of $`|H|^2`$ in space. If each reading must persist for a fixed fraction of the width, halving the time cancels that factor. The [curvature estimate](docs/Scaling.md) gives a cost per restored output that survives compression.

```math
n\alpha_0\tau_0 b_0 a_0^2\le r\int_{\mathcal U}|H|^2\,dV_4 .
```

Here $`n`$ counts individual pulses of amplitude at least $`a_0`$. Their duration is at least $`\tau_0\lambda`$, the lapse stays above $`\alpha_0`$ and the detector has a uniform positive calibration $`b_0`$. At most $`r`$ pulse regions overlap. With a finite right side only finitely many can pass this test. Finite total mass alone does not bound that integral. A singular limit could still have divergent curvature cost. This geometric detector and the coordinate projections in the collision have different assumptions.

## A separate plane-wave experiment

Two plane gravitational waves meet. Each word has eight equal intervals with a prescribed direction in [polarization space](experiments/vacuum/angles.txt). A slot immediately after it is initially quiet. We solve the two-polarization vacuum equations and measure what appears in that slot on the opposite side. The solvers receive the angles, never the desired answer.

At 32-fold compression, one measured slope was within 0.064% of its target $`+0.03`$ or $`-0.03`$ at the sampled points. The sign was right for all four inputs. The other polarization retained information about the inputs.

**A test that can catch a false positive.** Let $`c`$ and $`d`$ vary independently on the next two gates. Count a row only if both children answer correctly. Then remove the short connecting signal while leaving the earlier part of the field alone.

| Receiver | Intact | Signal erased | First component reversed |
|---|---:|---:|---:|
| Same input word at 64-fold compression | 7/16 | 7/16 | 7/16 |
| Different, tuned input word at 32-fold compression | 16/16 | 16/16 | 16/16 |
| Manually isolated receiver with its own settings | 16/16 | 7/16 | 4/16 |

The tuned result survives deletion. The earlier field provides another route for the information. The last row shows that a receiver can be made sensitive to this slot if we manually replace the earlier field and isolate one component. These edits are diagnostic tests. No gravitational mechanism performed them. Equal counts alone do not mean the fields were identical.

### Why speeding up the wave cannot fix this design

Imagine tracing a curve with a pen. You can draw the same curve twice as fast, but that cannot make a short stroke into a long one. Here the curve is the polarization state $`F=(\varphi,W)`$ with length

```math
\ell=\int\sqrt{(\varphi')^2+e^{-2\varphi}(W')^2}\,dt .
```

The input word has length $`B=1.28`$. For any choice of polarization directions at this constant speed, assuming a regular interaction, either quiet slot of width $`1/k`$ satisfies

```math
\frac{\ell_{\mathrm{slot}}}{B}\le\frac{160}{33k}\le\frac{5}{33}\qquad(k\ge32).
```

This ratio measures polarization length. Energy obeys a different law. The [full proof](docs/Transport.md) uses the vacuum equations. Their rotation terms turn the polarization vectors without increasing their lengths. Bounding the remaining terms and integrating from the empty slot gives the inequality. An independent calculation puts the largest attainable ratio after both slots cross near **5.18%** at $`k=32`$.

Taking the entire outgoing wave instead preserves differences between histories at fixed area. Trying to fit two complete copies on both original axes also runs into focusing. Plane waves extend indefinitely sideways. This experiment makes no claim of finite total gravitational energy for those waves.

## Could the record escape in another direction?

We can prescribe finite-energy radiation in disjoint angular regions. Send one copy into a pair of opposite cones, the second into another pair, and the record into the remaining pair. For unit inputs at $`k=8`$ the three allocations are $`1/8,1/8,7/4`$. Opposite cones balance momentum.

The [radiation experiment](docs/Radiation.md) checks the budget direction by direction. A second construction checks integrated constraints on the far field. Neither evolves an incoming localized wave into the specified outgoing beams. In particular a single outgoing beam has a different angular shape from the required next input.

There is a catch. This prescription already illuminates the history cones on the way in. Suppose they instead start dark, with an empty strip separating them from the beams. Under [matched vacuum boundary conditions](docs/Angular.md) an exactly dark strip prevents any net transfer into those cones. Allowing some radiation in the strip gives the necessary bound

```math
T E_{\rm strip} \ge 0.0108972\, E_{\rm history}^2 .
```

Here the duration bound applies to each direction in the strip. At 8× compression with unit strip duration, putting 1.75 units in the history cones requires at least another 0.03337 units in the strip. The budget was already exhausted. Other routes, including history at different times or in previously illuminated directions, remain possible. Run `python3 experiments/radiation/collar.py` to check the constants.

**What would change the answer?** Evolve the full localized data through the first gate and its two children. Show that one fixed geometry routes the record away and gives both children complete, reusable inputs. Change the record at fixed signal and check that neither child is affected. Remove the signal and check that the children lose the necessary information. Account for finite total energy and a specified external detector.

## Reproduce the research checks

Use Python 3.10 or newer with NumPy and SciPy, a C++17 compiler, Bash and Lean 4.34.1. The examples need no compiler. The full check uses temporary build files. It needs no external datasets.

```bash
python3 -m pip install -r requirements.txt
bash tools/check.sh
# Optional parallel integration with a CUDA compiler and compatible device
RUN_CUDA=1 bash tools/check.sh
```

Set `NVCC` and `ARCH` if your compiler path or target differs from the defaults. The [offline verification log](results/verification.txt) covers the CPU suite. The [parallel circuit run](results/check.txt) records the earlier CUDA tree test. The [nonlinear collision suite](docs/Collision.md#reproduce-or-challenge-this-result) runs separately. Use [Docker](docs/Reproduction.md) to build the CPU environment. Success includes reproducing the expected negative controls. For just the formal checks run `python3 tools/check_proofs.py`.

| Lean file | Checked statements | Scope |
|---|---:|---|
| [History.lean](formal/History.lean) | 19 | Record ambiguity, rail margins, accounting and conditional finite-tree composition |
| [Transport.lean](formal/Transport.lean) | 13 | Area invariants and aligned transport identities, including telescoping a discrete flux |
| [Interface.lean](formal/Interface.lean) | 14 | Fork and adder, synchronous XOR obstruction, budget recurrence, flux identities and constants for the slot bound |
| [Localized.lean](formal/Localized.lean) | 18 | Phase symmetry, mixed response, derivative scaling, angular budget and finite arithmetic for the initial data |
| [Scaling.lean](formal/Scaling.lean) | 17 | Width and overlap inequalities, pulse counts and finite curvature accounting |
| [Sign.lean](formal/Sign.lean) | 15 | Rational enclosures and positivity of the exported first-variation gaps and Bernstein coefficients |

The 96 statements use the Lean standard library, with an axiom report for every theorem. There are no admitted proofs or custom axioms. The differential equations and continuum comparison are written mathematics. Lean does not certify the solvers, compiler or a physical computer.

To rebuild the paper with a full TeX Live installation, run `cd paper` and run `pdflatex GravityComputer.tex` twice. The [source](paper/GravityComputer.tex) includes the diagrams and bibliography.

To check the equations run `python3 tools/check_math.py`. After pushing, run `python3 tools/github_math.py` in a clean checkout with the GitHub CLI signed in. It compares every formula with the text GitHub passes to its math renderer. For an optional local typesetting check, make the Node package `mathjax-full@3.2.2` available and run `python3 tools/check_math.py --json | node tools/render_math.cjs`.

## License

The code and formal proofs use the [MIT license](LICENSE). The paper, including its TeX source and original figures, uses [CC BY 4.0](paper/LICENSE.md).

[source]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L134-L156
[restore]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17896-L17901
