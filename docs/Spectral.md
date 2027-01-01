# A NAND gate in spectral coordinates

For a single on/off amplitude, silence means zero. Every homogeneous polynomial of positive degree sends silence to silence. NAND needs the opposite on input 00. We can represent zero with a pulse of its own.

OpenAI's [*Vacuum gravitational collapse I*][paper] (30 December 2026) uses a fixed finite program to regenerate wave spectra during collapse. [Theorems A and B][ab] concern the spacetime and incoming radiation. The computation in [§5][regen] and [Vh2.2–Vi1.2][vi] is a means of constructing that evolution. Here we take a small part of the spectral algebra and give it a different job.

## Encoding and operation

Represent each bit with two complex amplitudes, e<sub>0</sub> = (1, 0) and e<sub>1</sub> = (0, 1). The position of the pulse carries the bit. Physical silence (0, 0) is outside the code.

In [Co2.2][co] the leading interaction on embedded, filtered scalar spectra is

<p align="center"><img src="equations/c2e4d11e92c9fc5ac985.png" alt="Q(f_(1),f_(2),f_(3),f_(4))=f_(1)f_(2)f_(3)f_(4)^(―)." width="261"></p>

Four identical arguments give &#124;f&#124;<sup>4</sup>. A second interaction and a weighted sum yield the restoring polynomial from [Cp2.1][cp] and [Vi1.1][vi],

<p align="center"><img src="equations/432e4e9fe0b68f3a7766.png" alt="ϕ(z)=(4&#124;z&#124;^(4)−&#124;z&#124;^(16))/(3)." width="202"></p>

For rail pairs a, b, form X<sub>i</sub> = &#124;a<sub>i</sub>&#124;<sup>4</sup>, Y<sub>j</sub> = &#124;b<sub>j</sub>&#124;<sup>4</sup> and m<sub>ij</sub> = Q(X<sub>i</sub>, Y<sub>j</sub>, X<sub>i</sub>, Y<sub>j</sub>) = X<sub>i</sub><sup>2</sup>Y<sub>j</sub><sup>2</sup>. Use the same rule at every node,

<p align="center"><img src="equations/ede572190fdb288dff05.png" alt="s=(ϕ(m_(11)),ϕ(m_(00)+m_(01)+m_(10))),  /  h=(ϕ(m_(00)),ϕ(m_(01)),ϕ(m_(10)),ϕ(m_(11)))." width="350"></p>

Send s to each child and retain h in separate coordinates. The polynomials inside ϕ are homogeneous of degree four in X, Y, as required by Vi1.1. The extra coordinates implement our history map.

| Inputs | Each child sees | History in order 00, 01, 10, 11 |
| --- | --- | --- |
| 00 | (0, 1) | (1, 0, 0, 0) |
| 01 | (0, 1) | (0, 1, 0, 0) |
| 10 | (0, 1) | (0, 0, 1, 0) |
| 11 | (1, 0) | (0, 0, 0, 1) |

On exact inputs one monomial equals one and the others vanish. Since ϕ fixes both values, s encodes NAND and the occupied history coordinate recovers both input bits. Continuous perturbations and phase information are generally lost. The map is injective only on the stated discrete code in this argument.

## A uniform error bound

Suppose each complex input amplitude is within ϵ ≤ 2<sup>−16</sup> of its target. The maximum output error over both child ports and the history is at most 21675ϵ<sup>2</sup>. For ϵ &#62; 0 this is less than ϵ/3.

**Proof.** Each monomial is the product of two eighth powers of absolute amplitudes. The one that should equal one lies between (1 − ϵ)<sup>16</sup> and (1 + ϵ)<sup>16</sup>. Its deviation is bounded by

<p align="center"><img src="equations/a23002de0324a885d9fa.png" alt="(1+ϵ)^(16)−1≤(16ϵ)/(1−16ϵ)," width="235"></p>

by bounding the binomial coefficients by 16<sup>k</sup> and summing a geometric series. Every other monomial is at most (1 + ϵ)<sup>8</sup>ϵ<sup>8</sup> ≤ 2ϵ<sup>8</sup>. Thus any argument t to ϕ that should equal one satisfies &#124;t − 1&#124; ≤ 17ϵ. Any that should vanish is at most 6ϵ<sup>8</sup>.

For t ≥ 0 there is an exact identity,

<p align="center"><img src="equations/0006f6ed3318da428dea.png" alt="1−ϕ(t)=((t^(4)−1)^(2)(t^(8)+2t^(4)+3))/(3)." width="322"></p>

When &#124;t − 1&#124; ≤ 17ϵ &#60; 0.001, we have &#124;t<sup>4</sup> − 1&#124; ≤ 5&#124;t − 1&#124; by factoring the difference of fourth powers, and (t<sup>8</sup> + 2t<sup>4</sup> + 3)/3 &#60; 3. The error is at most 75(17ϵ)<sup>2</sup> = 21675ϵ<sup>2</sup>. Near zero it is at most 4(6ϵ<sup>8</sup>)<sup>4</sup>/3 = 1728ϵ<sup>32</sup>. This proves the bound.

An extra error of at most ϵ/2 per transmitted amplitude still leaves each child input inside the same ball. With a fresh second input within ϵ of its code, induction gives the bound at every finite depth. The proof uses normalized coordinates throughout.

## Reproduce the test

Run [the example](../examples/spectral.py) with Python 3 from the repository root.

~~~sh
python3 examples/spectral.py --depth 10 --copies 16 --seed 7
~~~

The script checks each exact input pair. It then grows 16 trees per pair, for 64 trees and 64(2<sup>10</sup> − 1) = 65, 472 gates. One tree per input pair gets coherent positive perturbations. The others get random complex phases. Root amplitudes and fresh partner inputs get perturbations of magnitude 2<sup>−16</sup>. The wires get half that. The children consume the actual outgoing amplitudes with no threshold or reset. The largest error over the run was 1.91043 × 10<sup>−6</sup>, below the bound 5.04660 × 10<sup>−6</sup>.

A separate control follows one path starting with (0, 1 + 2<sup>−16</sup>) and an exact partner bit 1 at each step. No new noise enters. Removing ϕ raises the active amplitude to the eighth power on every step. Its deviation passes 0.5 at level 5. With ϕ it stays below 0.5 through level 10.

## What still has to be built

The normalized squared norms already expose the missing physical step. The two input bits together carry norm squared 2. The two copies and the history together carry 3. Equal unit-energy modes would violate a passive energy budget. Any physical construction must account for the normalization at each scale and show that the resulting modes actually reach their destinations. A history coordinate in this example is a label. Showing that its content escapes as gravitational radiation requires a scattering calculation. [Theorem 9.1][arrival] concerns the first light rays reaching an observer and the vanishing received-to-emitted frequency ratio. It supplies no decoder for these coordinates.

[paper]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/paper.pdf
[ab]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L253-L355
[regen]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L2511-L2533
[co]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15935-L15961
[cp]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L16035-L16045
[vi]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17854-L17913
[arrival]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L4434-L4462
