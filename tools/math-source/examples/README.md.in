# From two real amplitudes to a binary adder

Run from the repository root with Python 3.9 or later. These programs use the standard library. They model a **specified** interaction between modes. Whether gravity can implement it is open.

| Command | What to look for |
| --- | --- |
| `python3 -m examples.cascade` | All 16 ways to feed a gate and its two children, with signed input errors |
| `python3 -m examples.xor` | The actual amplitudes left on the rails after four NANDs |
| `python3 -m examples.half_adder` | Sum and carry aligned at level 3 |
| `python3 -m examples.add 5 3` | Three-bit addition with a four-bit result, `101 + 011 = 1000` |
| `python3 -m examples.scaling` | How fast a single answer pulse fades as the word gets wider |
| `python3 -m unittest discover -s tests -v` | Truth tables, reverse checks, energy accounting and failure cases |

## Follow one wave

A pulse uses two real amplitudes. Zero is $`(1,0)`$ and one is $`(0,1)`$. Give the first operand a small negative leak. Its sign is still in the history after the two useful outputs leave.

```python
from gravity_computer import encode, nand

a, b = encode(1, gain=0.93, leak=-0.02), encode(1)
gate = nand(a, b)
print(gate.left, gate.right)
print(gate.reverse())  # recovers both signed input pulses

left = nand(gate.left, encode(1))
right = nand(gate.right, encode(0))
print(left.left.read(), right.left.read())  # 1 1
```

The outputs have identical local amplitudes. Each lasts $`1/k`$ as long as its inputs. A unit pulse at level $`j`$ costs $`k^{-j}`$ in the initial units. A gate diverts exactly $`2/k`$ energy units, measured at its own level, into its two outgoing ports. The remaining energy stays in four history modes.

For an audited run, use `Circuit`. Each wire can be consumed once, and the two inputs must have the same clock level.

```python
from gravity_computer import Circuit, encode

net = Circuit(k=8)
a = net.launch("a", encode(1))
b = net.launch("b", encode(0))
p, q = net.nand("first", a, b)
carry, spare = net.nand("second", p, q)
run = net.finish(carry=carry)
print(run.read("carry"))  # AND(1, 0) = 0
print(run.audit())        # includes the spare port
print(run.recover())      # walks backwards from the terminal ports
```

`recover()` uses wiring and histories. The trace stores no copy of the initial amplitudes. `audit()` verifies both outputs and the energy balance up to floating-point tolerance. Different inputs can produce exactly the same useful outputs and energy. To distinguish another consistent run, pass a trusted reference to `run.audit({"a": encode(1), "b": encode(0)})`.

## Why pay for extra inputs?

Let $`q(x)=x_1^2/\lVert x\rVert^2`$ be the fraction of pulse energy in rail one. NAND sends $`q(a)q(b)=t`$ to

```math
\begin{aligned}
f(t)&=\frac{(1-t)^2}{(1-t)^2+t^2},\\[2pt]
f'(t)&=\frac{-2t(1-t)}{((1-t)^2+t^2)^2}\leq 0.
\end{aligned}
```

If every variable enters at level zero in the same encoding, each NAND reverses the direction of monotonicity. With only equal-level gates and ordinary wires, every even level is nondecreasing in all input fractions and every odd level is nonincreasing. Final intensity comparison preserves this ordering away from ties. XOR increases with the first bit when the second is zero and decreases when it is one. This restricted network cannot produce XOR.

Our solution supplies extra copies of external operands at later levels. For $`N(a,b)=\operatorname{NAND}(a,b)`$, take $`t=N(a,b)`$, then $`p=N(a,t)`$ and $`q=N(b,t)`$. The two uses of $`t`$ consume its two ports. The later uses of $`a,b`$ cost another $`2/k`$ for ideal inputs. Finally $`N(p,q)`$ is XOR. A half adder also needs $`N(t,t)`$ at the same final clock. Recomputing $`t`$ one level later adds $`2/k`$ to the bill. At $`k=8`$ the six gates consume 2.5 supplied units. Histories take 2.4609375 and all free ports take 0.0390625.

```python
from gravity_computer import N, compile_nand, encode

t = N("a", "b")
s = N(N("a", t), N("b", t))
run = compile_nand({"sum": s, "carry": N(t, t)}, {"a": encode(1), "b": encode(1)})
print(run.read("sum"), run.read("carry"))  # 0 1
print(run.sources)  # each paid launch and its clock level
```

Reuse the same `N` object to share an available port at the same level. A third use triggers recomputation. Each string leaf always requests a paid pulse. The compiler assumes external preparation at the specified times. Costs of clock control and routing lie outside this model.

## Why the energy curve flattens

The unsigned adder uses a ripple carry. Write $`t_i=N(a_i,b_i)`$ and $`p_i=a_i\oplus b_i`$ using the four-gate formula above. The low bit gives $`s_0=p_0`$ and $`c_0=N(t_0,t_0)`$. For $`i\ge1`$ use

```math
\begin{aligned}
u_i&=N(p_i,c_{i-1}),\\[2pt]
s_i&=p_i\oplus c_{i-1},\\[2pt]
c_i&=N(t_i,u_i).
\end{aligned}
```

For width $`n\ge2`$, all named answers finish at level $`D=2n+2`$. The first full addition has carry depth 5 and sum depth 6. Each further bit adds two to the deepest path. The following counts describe this compiler, with no optimality claim.

| Part | Instances | NANDs per instance | Paid launches per instance |
| --- | ---: | ---: | ---: |
| Sum XOR, including $`p_0`$ | $`n`$ | 4 | 4 for $`p_0`$, otherwise 0 |
| Other partial XORs $`p_i`$ | $`n(n-1)`$ | 4 | 4 |
| Low carry $`c_0`$ | $`2(n-1)`$ | 2 | 2 |
| Other carries $`c_i`$ | $`1+(n-1)(n-2)`$ | 3 | 2 |

To see the counts, each sum $`s_i`$ for $`i\ge1`$ requests $`p_i`$ and $`c_{i-1}`$ at both $`D-2`$ and $`D-3`$. A carry $`c_i`$ for $`i\ge1`$ at level $`d`$ requests the same pair at $`d-2`$. Starting with $`c_{n-1}`$ at $`D`$ and walking down the bit indices gives exactly these distinct levels, with both ports serving coincident requests.

* For $`0\le i\lt n-1`$, the carry $`c_i`$ ends once at each level from $`2i+3`$ through $`D-2`$.
* For $`1\le i\lt n`$, the partial $`p_i`$ ends once at each level from $`2i+1`$ through $`D-2`$.

Each XOR needs two ports of its internal NAND. A coincident third request for that NAND therefore costs an additional gate. Summing the table gives $`7n^2-5n+5`$ NAND gates and $`6n^2-6n+6`$ paid pulses.

An external-input XOR ending at $`d`$ needs two launches at $`d-2`$ and two at $`d-3`$. Each carry ending at $`d`$ needs two at $`d-2`$ for $`t_i`$. Collect these terms by launch level. With $`z=1/k`$ the ideal input energy is

```math
\begin{aligned}
E_n&=2(1+2z)\left[z^{2n-1}+(1+z)\sum_{r=0}^{n-2}(r+1)z^{2r}\right]\\[2pt]
&\longrightarrow \frac{2(1+2z)}{(1-z)(1-z^2)}.
\end{aligned}
```

At $`k=8`$, the limit is about 2.90249433. A 32-bit run uses 7,013 gates and 5,958 external pulses. **One named answer port has energy $`8^{-66}\approx2.49\times10^{-60}`$** in the initial units. Reading normalized coefficients in software assumes access to that increasingly weak signal. The bounded input sum provides no fixed-noise guarantee for an external reader.
