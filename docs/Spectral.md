# A NAND gate in spectral coordinates

For a single on/off amplitude, silence means zero. Every homogeneous polynomial of positive degree sends silence to silence. NAND needs the opposite on input 00. We can represent zero with a pulse of its own.

OpenAI's [*Vacuum gravitational collapse I*][paper] (30 December 2026) uses a fixed finite program to regenerate wave spectra during collapse. [Theorems A and B][ab] concern the spacetime and incoming radiation. The computation in [§5][regen] and [Vh2.2–Vi1.2][vi] is a means of constructing that evolution. Here we take a small part of the spectral algebra and give it a different job.

## Encoding and operation

Represent each bit with two complex amplitudes, $`e_0=(1,0)`$ and $`e_1=(0,1)`$. The position of the pulse carries the bit. Physical silence $`(0,0)`$ is outside the code.

In [Co2.2][co] the leading interaction on embedded, filtered scalar spectra is

```math
Q(f_1,f_2,f_3,f_4)=f_1f_2\overline{f_3f_4}.
```

Four identical arguments give $`|f|^4`$. A second interaction and a weighted sum yield the restoring polynomial from [Cp2.1][cp] and [Vi1.1][vi],

```math
\phi(z)=\frac{4|z|^4-|z|^{16}}{3}.
```

For rail pairs $`a,b`$, form $`X_i=|a_i|^4`$, $`Y_j=|b_j|^4`$ and $`m_{ij}=Q(X_i,Y_j,X_i,Y_j)=X_i^2Y_j^2`$. Use the same rule at every node,

```math
\begin{aligned}
s&=\left(\phi(m_{11}),\ \phi(m_{00}+m_{01}+m_{10})\right),\\[2pt]
h&=\left(\phi(m_{00}),\phi(m_{01}),\phi(m_{10}),\phi(m_{11})\right).
\end{aligned}
```

Send $`s`$ to each child and retain $`h`$ in separate coordinates. The polynomials inside $`\phi`$ are homogeneous of degree four in $`X,Y`$, as required by Vi1.1. The extra coordinates implement our history map.

| Inputs | Each child sees | History in order 00, 01, 10, 11 |
| --- | --- | --- |
| 00 | $`(0,1)`$ | $`(1,0,0,0)`$ |
| 01 | $`(0,1)`$ | $`(0,1,0,0)`$ |
| 10 | $`(0,1)`$ | $`(0,0,1,0)`$ |
| 11 | $`(1,0)`$ | $`(0,0,0,1)`$ |

On exact inputs one monomial equals one and the others vanish. Since $`\phi`$ fixes both values, $`s`$ encodes NAND and the occupied history coordinate recovers both input bits. Continuous perturbations and phase information are generally lost. The map is injective only on the stated discrete code in this argument.

## A uniform error bound

Suppose each complex input amplitude is within $`\epsilon\le 2^{-16}`$ of its target. The maximum output error over both child ports and the history is at most $`21675\epsilon^2`$. For $`\epsilon\gt 0`$ this is less than $`\epsilon/3`$.

**Proof.** Each monomial is the product of two eighth powers of absolute amplitudes. The one that should equal one lies between $`(1-\epsilon)^{16}`$ and $`(1+\epsilon)^{16}`$. Its deviation is bounded by

```math
(1+\epsilon)^{16}-1\le \frac{16\epsilon}{1-16\epsilon},
```

by bounding the binomial coefficients by $`16^k`$ and summing a geometric series. Every other monomial is at most $`(1+\epsilon)^8\epsilon^8\le 2\epsilon^8`$. Thus any argument $`t`$ to $`\phi`$ that should equal one satisfies $`|t-1|\le 17\epsilon`$. Any that should vanish is at most $`6\epsilon^8`$.

For $`t\ge 0`$ there is an exact identity,

```math
1-\phi(t)=\frac{(t^4-1)^2(t^8+2t^4+3)}{3}.
```

When $`|t-1|\le 17\epsilon\lt 0.001`$, we have $`|t^4-1|\le5|t-1|`$ by factoring the difference of fourth powers, and $`(t^8+2t^4+3)/3\lt 3`$. The error is at most $`75(17\epsilon)^2=21675\epsilon^2`$. Near zero it is at most $`4(6\epsilon^8)^4/3=1728\epsilon^{32}`$. This proves the bound.

An extra error of at most $`\epsilon/2`$ per transmitted amplitude still leaves each child input inside the same ball. With a fresh second input within $`\epsilon`$ of its code, induction gives the bound at every finite depth. The proof uses normalized coordinates throughout.

## Reproduce the test

Run [the example](../examples/spectral.py) with Python 3 from the repository root.

~~~sh
python3 examples/spectral.py --depth 10 --copies 16 --seed 7
~~~

The script checks each exact input pair. It then grows 16 trees per pair, for 64 trees and $`64(2^{10}-1)=65{,}472`$ gates. One tree per input pair gets coherent positive perturbations. The others get random complex phases. Root amplitudes and fresh partner inputs get perturbations of magnitude $`2^{-16}`$. The wires get half that. The children consume the actual outgoing amplitudes with no threshold or reset. The largest error over the run was $`1.91043\times10^{-6}`$, below the bound $`5.04660\times10^{-6}`$.

A separate control follows one path starting with $`(0,1+2^{-16})`$ and an exact partner bit 1 at each step. No new noise enters. Removing $`\phi`$ raises the active amplitude to the eighth power on every step. Its deviation passes $`0.5`$ at level 5. With $`\phi`$ it stays below $`0.5`$ through level 10.

## What still has to be built

The normalized squared norms already expose the missing physical step. The two input bits together carry norm squared 2. The two copies and the history together carry 3. Equal unit-energy modes would violate a passive energy budget. Any physical construction must account for the normalization at each scale and show that the resulting modes actually reach their destinations. A history coordinate in this example is a label. Showing that its content escapes as gravitational radiation requires a scattering calculation. [Theorem 9.1][arrival] concerns the first light rays reaching an observer and the vanishing received-to-emitted frequency ratio. It supplies no decoder for these coordinates.

[paper]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/paper.pdf
[ab]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L253-L355
[regen]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2511-L2533
[co]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15935-L15961
[cp]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L16035-L16045
[vi]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17854-L17913
[arrival]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L4434-L4462
