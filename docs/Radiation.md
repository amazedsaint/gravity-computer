# A finite radiation budget for the history

We can ask a simpler question than how to make a gate. If the gate worked, could we write down candidate outgoing radiation that carries two copies and the complete record at finite cost? We use prescribed data at null infinity, where outgoing gravitational radiation is measured. Everything in this note is a boundary calculation.

## Energy and pulse shape

Use geometric units, an agreed Bondi frame and angular mean <img src="equations/1e250fcb8a1f856fc7da.png" alt="⟨f⟩=(4π)^(−1)∫fdΩ" width="141" align="middle">. News N<sub>AB</sub> is the time derivative of the shear C<sub>AB</sub>. Write

<p align="center"><img src="equations/491bfad25b53a5cf5cff.png" alt="F(ω)=(1)/(8)∫N_(AB)N^(AB)du,  /  E=⟨F⟩,  /  p=⟨ωF⟩." width="249"></p>

These are the fluence in our normalization, total radiated energy and radiated momentum. The vacuum equation for the mass aspect is ∂<sub>u</sub>m = D<sub>A</sub>D<sub>B</sub>N<sup>AB</sup>/4 − N<sub>AB</sub>N<sup>AB</sup>/8. See [Flanagan and Nichols, Eqs. 2.11a and 2.11b](https://arxiv.org/abs/1510.03386) for conventions and the angular equation. We choose packets with <img src="equations/30712e3ee71430f6bcd4.png" alt="∫Ndu=0" width="83" align="middle">. Thus the net shear change vanishes and Δm = −F on the outgoing side. Zero net shear does not require the time trace to vanish. The record lives in that trace.

Take the derivatives of the functions

<p align="center"><img src="equations/64743735528d31b452a5.png" alt="b_(j)(t)=exp(1−(1)/(1−4t^(2)))sin⁡(2πjt),&#124;t&#124;&lt;1/2," width="437"></p>

extended by zero elsewhere. Orthonormalize the derivatives in the time integral to obtain h<sub>j</sub>. The h<sub>j</sub> are even, compactly supported and have zero integral. Their primitives are odd. Consequently <img src="equations/a10be67eda80b1693d5b.png" alt="∫th_(i)h_(j)dt=0" width="100" align="middle"> and <img src="equations/6d6c92fb39267d34c8d0.png" alt="∫h_(i)∫_(−∞)^(t)h_(j)dsdt=0" width="148" align="middle">, with the inner integrand evaluated at s. Numerical tests use a separate grid for orthonormalization.

For a mode of duration d, replace t by (u − u<sub>0</sub>)/d with no change in news amplitude. Its integrated energy multiplies by d. This convention differs from time-compressing a fixed shear trajectory, which increases the derivative. In particular it cannot justify applying the circuit energy rule to the plane experiment.

## Disjoint directions

[ports.py](../experiments/radiation/ports.py) uses three pairs of opposing caps. On each axis i the amplitude is proportional to

<p align="center"><img src="equations/54ebcc1c12ab84350af4.png" alt="g_(i)(ω)=exp(1−(0.2)/(&#124;ω_(i)&#124;−0.8))when&#124;ω_(i)&#124;&gt;0.8" width="440"></p>

and vanishes elsewhere. Normalize so f<sub>i</sub> = g<sub>i</sub><sup>2</sup> has unit mean. Since 2(0.8)<sup>2</sup> &#62; 1, at most one pair contributes at any point on the sky. The antipodal symmetry makes the net momentum zero. A smooth unit trace-free polarization tensor T<sub>i</sub> exists on each cap. Project a transverse reference vector into its tangent plane and complete an orthonormal frame. On that cap set <img src="equations/1a3e9fe0296b54ca813e.png" alt="N=√(8)g_(i)T_(i)∑_(j)v_(j)h_(j)" width="151" align="middle">. Its fluence is df<sub>i</sub>‖v‖<sup>2</sup>.

For two unit inputs define the following allocation independently of the bits.

| Packet | Center | Duration | Fluence |
|---|---:|---:|---|
| Operand A, incoming | −1 | 1 | (f<sub>L</sub> + f<sub>R</sub>)/(2k) + (1 − 1/k)f<sub>H</sub> |
| Operand B, incoming | +1 | 1 | Same as A |
| Left copy, outgoing | 0 | 1/k | f<sub>L</sub>/k |
| Right copy, outgoing | 0 | 1/k | f<sub>R</sub>/k |
| Record, outgoing | 0 | 1 | (2 − 2/k)f<sub>H</sub> |

Incoming advanced time and outgoing retarded time have separately chosen origins. The table is a comparison of integrals, with no claim about a common transit time. Use the two operand coefficients in two orthogonal modes per incoming slot. For outputs use the actual restored vectors and four history coefficients from the conservative gate.

The incoming and outgoing fluences agree direction by direction after antipodal identification. Each side has total energy two. Both first moments about the stated origins cancel. Projecting the sampled signal at one direction per cap recovers the coefficients if the frame, clocks and profile are known. The numerical check covers 115,200 directions across 96 cases. The largest energy deviation is below 10<sup>−11</sup>.

The incoming profile already illuminates the history regions. The calculation does not demonstrate gravity steering radiation into those regions. The outgoing signal occupies one pair of caps while each incoming operand spans all pairs. Turning one into the other would require a physical change of profile.

## Disjoint times

[news.py](../experiments/radiation/news.py) tests a different arrangement. Project an orthonormal basis of five real, symmetric trace-free Cartesian tensors into the tangent plane of the sky and remove the two-dimensional trace to get T<sub>i</sub>(ω). The squared norms sum to two at every direction because this is a projection onto a two-dimensional space. Use <img src="equations/6920b41bb4ef0604db19.png" alt="N=2∑_(i)T_(i)h_(i)" width="107" align="middle"> times each slot coefficient. For coefficient v and duration d the fluence is dv<sup>2</sup> everywhere. Four short output slots precede four record slots.

In the convention J<sub>A</sub> = N<sub>A</sub> − uD<sub>A</sub>m for the shifted angular aspect, the integrated mass-gradient contribution involves the angular derivative of the first moment of fluence. That moment is constant on the sphere. The linear shear contribution vanishes by the zero shear integrals. Mixed news and shear terms vanish by time parity and disjoint supports. The code evaluates these terms using analytic angular derivatives, checks reconstruction along a ray and deliberately overlaps two slots to break the readout.

## Reproduction and limits

~~~bash
export PYTHONPATH="$PWD/experiments/modal"
python3 experiments/radiation/ports.py
python3 experiments/radiation/news.py
~~~

The outgoing record would be recoverable by a sufficiently calibrated observer. These checks do not solve the scattering problem. Specifying both incoming and outgoing data independently generally overdetermines a vacuum evolution. We still need one solution that maps the proposed inputs into the required outputs and feeds those outputs to the next gates.
