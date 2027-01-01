# A finite radiation budget for the history

We can ask a simpler question than how to make a gate. If the gate worked, could we write down candidate outgoing radiation that carries two copies and the complete record at finite cost? We use prescribed data at null infinity, where outgoing gravitational radiation is measured. Everything in this note is a boundary calculation.

## Energy and pulse shape

Use geometric units, an agreed Bondi frame and angular mean $`\langle f\rangle=(4\pi)^{-1}\int f\,d\Omega`$. News $`N_{AB}`$ is the time derivative of the shear $`C_{AB}`$. Write

```math
\begin{aligned}
F(\omega)&=\frac{1}{8}\int N_{AB}N^{AB}\,du,\\[2pt]
E&=\langle F\rangle,\\[2pt]
\mathbf p&=\langle\omega F\rangle .
\end{aligned}
```

These are the fluence in our normalization, total radiated energy and radiated momentum. The vacuum equation for the mass aspect is $`\partial_u m=D_A D_B N^{AB}/4-N_{AB}N^{AB}/8`$. See [Flanagan and Nichols, Eqs. 2.11a and 2.11b](https://arxiv.org/abs/1510.03386) for conventions and the angular equation. We choose packets with $`\int N\,du=0`$. Thus the net shear change vanishes and $`\Delta m=-F`$ on the outgoing side. Zero net shear does not require the time trace to vanish. The record lives in that trace.

Take the derivatives of the functions

```math
b_j(t)=\exp\!\left(1-\frac{1}{1-4t^2}\right)\sin(2\pi jt),\quad |t|<1/2,
```

extended by zero elsewhere. Orthonormalize the derivatives in the time integral to obtain $`h_j`$. The $`h_j`$ are even, compactly supported and have zero integral. Their primitives are odd. Consequently $`\int t h_i h_j\,dt=0`$ and $`\int h_i\int_{-\infty}^t h_j\,ds\,dt=0`$, with the inner integrand evaluated at $`s`$. Numerical tests use a separate grid for orthonormalization.

For a mode of duration $`d`$, replace $`t`$ by $`(u-u_0)/d`$ with no change in news amplitude. Its integrated energy multiplies by $`d`$. This convention differs from time-compressing a fixed shear trajectory, which increases the derivative. In particular it cannot justify applying the circuit energy rule to the plane experiment.

## Disjoint directions

[ports.py](../experiments/radiation/ports.py) uses three pairs of opposing caps. On each axis $`i`$ the amplitude is proportional to

```math
g_i(\omega)=\exp\!\left(1-\frac{0.2}{|\omega_i|-0.8}\right)
\quad\text{when}\quad |\omega_i|>0.8
```

and vanishes elsewhere. Normalize so $`f_i=g_i^2`$ has unit mean. Since $`2(0.8)^2\gt 1`$, at most one pair contributes at any point on the sky. The antipodal symmetry makes the net momentum zero. A smooth unit trace-free polarization tensor $`T_i`$ exists on each cap. Project a transverse reference vector into its tangent plane and complete an orthonormal frame. On that cap set $`N=\sqrt{8}\,g_i T_i\sum_j v_j h_j`$. Its fluence is $`d f_i\lVert v\rVert^2`$.

For two unit inputs define the following allocation independently of the bits.

| Packet | Center | Duration | Fluence |
|---|---:|---:|---|
| Operand A, incoming | $`-1`$ | 1 | $`(f_L+f_R)/(2k)+(1-1/k)f_H`$ |
| Operand B, incoming | $`+1`$ | 1 | Same as A |
| Left copy, outgoing | 0 | $`1/k`$ | $`f_L/k`$ |
| Right copy, outgoing | 0 | $`1/k`$ | $`f_R/k`$ |
| Record, outgoing | 0 | 1 | $`(2-2/k)f_H`$ |

Incoming advanced time and outgoing retarded time have separately chosen origins. The table is a comparison of integrals, with no claim about a common transit time. Use the two operand coefficients in two orthogonal modes per incoming slot. For outputs use the actual restored vectors and four history coefficients from the conservative gate.

The incoming and outgoing fluences agree direction by direction after antipodal identification. Each side has total energy two. Both first moments about the stated origins cancel. Projecting the sampled signal at one direction per cap recovers the coefficients if the frame, clocks and profile are known. The numerical check covers 115,200 directions across 96 cases. The largest energy deviation is below $`10^{-11}`$.

The incoming profile already illuminates the history regions. The calculation does not demonstrate gravity steering radiation into those regions. The outgoing signal occupies one pair of caps while each incoming operand spans all pairs. Turning one into the other would require a physical change of profile.

## Disjoint times

[news.py](../experiments/radiation/news.py) tests a different arrangement. Project an orthonormal basis of five real, symmetric trace-free Cartesian tensors into the tangent plane of the sky and remove the two-dimensional trace to get $`T_i(\omega)`$. The squared norms sum to two at every direction because this is a projection onto a two-dimensional space. Use $`N=2\sum_i T_i h_i`$ times each slot coefficient. For coefficient $`v`$ and duration $`d`$ the fluence is $`d v^2`$ everywhere. Four short output slots precede four record slots.

In the convention $`J_A=N_A-uD_A m`$ for the shifted angular aspect, the integrated mass-gradient contribution involves the angular derivative of the first moment of fluence. That moment is constant on the sphere. The linear shear contribution vanishes by the zero shear integrals. Mixed news and shear terms vanish by time parity and disjoint supports. The code evaluates these terms using analytic angular derivatives, checks reconstruction along a ray and deliberately overlaps two slots to break the readout.

## Reproduction and limits

~~~bash
export PYTHONPATH="$PWD/experiments/modal"
python3 experiments/radiation/ports.py
python3 experiments/radiation/news.py
~~~

The outgoing record would be recoverable by a sufficiently calibrated observer. These checks do not solve the scattering problem. Specifying both incoming and outgoing data independently generally overdetermines a vacuum evolution. We still need one solution that maps the proposed inputs into the required outputs and feeds those outputs to the next gates.
