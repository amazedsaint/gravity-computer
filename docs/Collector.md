# How wide is a timing pulse?

A receiver that knows the arrival time in four directions can correct a gravitational wave measurement for a small delay. How much of one timing pulse can a finite array actually collect?

Narrow the angular spread and the wave spreads over a larger area. For a pulse confined to a cone of radius 0.1 milliradian at frequencies up to 900.9 Hz, **collecting half the squared wave amplitude on a planar disk requires a radius greater than 883,338.61 km**. Light takes more than 2.9465 s to travel from that rim to the center. The [timed exposure](Arrival.md) lasts only 0.27778 s.

This is a concentration theorem for a scalar wave on a flat plane with a specified norm. It applies to arbitrary coherent illumination within the cone. Timing a bright pulse may require far less than half of it. The bound alone does not rule out a clock.

[Size the array](../examples/receiver.html) · [SDK](../SDK.md#size-a-wave-collector) · [Rational calculation](../experiments/resonance/collector.py) · [Results](../results/collector.txt)

## Define the measurement

~~~text
   small angular cap              incoming wave
           ↓                            ↓
  transverse Fourier disk   →    physical collecting disk
       radius K                      radius R
                  product s = K R
~~~

At one frequency f resolve plane waves by their transverse wave vector p. Use a unitary two-dimensional Fourier transform on the receiving plane.

    u(x) = (1/2π) ∫ a(p) exp(i p·x) d²p.

Compare the integral of |u|² on the collecting disk with that on the whole plane. By Plancherel the latter is ∫|a|². Multiplying both by a frequency-only weight, for example (2πf)² for a time derivative, does not change the fraction. Integrate over all time to add frequencies without cross terms. A shorter window cannot collect more nonnegative intensity than this full-record bound relative to the same full incident norm.

We use a planar scalar intensity. For a tensor field one can sum over fixed Cartesian components with the same support and nonnegative weights. The argument does not derive a physical directional detector, a local gravitational stress tensor, a normal energy current with angle-dependent weighting or a signal-to-noise threshold. In particular, converting the directional pilot norm in the scattering calculation to a specific array observable requires the appropriate Jacobian and detector response.

For angular radius ρ the on-axis cap projects to |p|≤K with K=(2πf/c)sin ρ. A cap tilted by α and staying on the same hemisphere projects to an ellipse. Resolve the tilt in the first coordinate. Its boundary in units of 2πf/c is

    (sin α cos ρ + cos α sin ρ cos φ, sin ρ sin φ).

It lies in a translated disk of the same radius. Translation in p only multiplies u by a phase. Enlarging the support to this disk gives a necessary radius even for the ring pilots. Each pilot is considered separately. An aperture that mixes all four fields need not separate the readings.

## A quick bound for any disk

Rescale both disks to unit radius, preserving the norms. With s=KR the operator from incident amplitudes to collected amplitudes has kernel

    (s/2π) exp(i s p·x).

Its squared Hilbert–Schmidt norm is the double integral of the squared absolute kernel, s²/4. This is the sum of squared singular values. Thus the collected fraction is at most min(1,s²/4). The same bound follows by applying Cauchy–Schwarz to the incident integral at every point. A source concentrated in angle cannot produce an arbitrarily large spot intensity at fixed total energy.

For example, even the highest frequency can put at most 0.614% of a pilot on a disk of radius 83,000 km. For a specified fraction η, this estimate requires at least √η c/(π f sin ρ). At η=1/2 it gives about 749,000 km. There is room to improve it because some of the sum belongs to other modes.

## Find the best possible illumination

For a circular support and aperture the operator preserves angular harmonics. In the radial sector integrate over azimuth to get the Bessel function J₀. In variables x and y equal to squared radii on the two unit disks, normalized radial functions live in ordinary L²[0,1]. The symmetric amplitude operator is

    (H v)(x) = (s/2) ∫₀¹ J₀(s√(xy)) v(y) dy.

The factor 1/2 comes from r dr = d(r²)/2. This is the circular Slepian concentration problem. Compare [Simons and Wang, equations (67) and (71)](https://geoweb.princeton.edu/people/simons/PDF/reprints/GEM-2011.pdf) with angular order zero. Their planar Shannon number equals s²/4. The collected fraction in this sector has supremum ‖H‖². The question is whether any angular harmonic or complicated radial phase can beat the candidate. Here is a way to check without assuming the shape of the best beam.

Write t=s²/4. Near the threshold t<0.7. The alternating series

    J₀(s√(xy)) = Σⱼ (−txy)ʲ/(j!)²

lies above 1−txy>0. Find a positive polynomial v such that l v ≤ Hv ≤ h v, with 0<l≤h. Testing v gives ‖H‖≥l. For any complex g, apply Cauchy–Schwarz with positive kernel H(x,y) and weights v(y).

    |Hg(x)|² ≤ Hv(x) ∫ H(x,y)|g(y)|²/v(y) dy.

Integrate, use symmetry and apply Hv≤hv twice. This gives ‖H‖≤h even for signed or complex inputs. All other angular sectors together have squared Hilbert–Schmidt norm at most t−l². When t−l²<l² the radial sector wins. Orthogonality of the sectors then covers every incident field. This direct check avoids assuming a circularly symmetric maximizer.

## Reproduce the enclosure

Truncate the kernel after degree ten in xy. Its coefficient at degree j is cⱼ=(s/2)(−t)ʲ/(j!)². Acting on v=Σᵢ vᵢ xⁱ gives coefficients

    yⱼ = cⱼ Σᵢ vᵢ/(i+j+1).

Start at v=1 and repeat twelve times, dividing by the new constant term and rounding to 24 decimal places. These steps only find a useful polynomial. Take its coefficients as exact rational numbers. Put m=v₀−Σᵢ |vᵢ| where the sum runs over positive indices. Check m>0. With r=y₀ and v₀=1, a bound for |Hv/v−r| is

    δ = [Σⱼ |yⱼ−r vⱼ| + (s/2)t¹¹ Σᵢ|vᵢ|/(11!)²] / m.

The last term bounds the integrated alternating tail for every x. Use l=r−δ and h=r+δ. No convergence rate of the polynomial search enters the proof.

| s | Lower bound on best fraction | Upper bound |
|---:|---:|---:|
| 1.6678729536 | 0.499999999984151 | 0.499999999984163 |
| 1.6678729537 | 0.500000000025437 | 0.500000000025450 |

The optimum cannot decrease as the aperture grows. It is continuous by continuity of the rescaled kernel in squared integral norm. In fact a nonzero band-limited maximizer has positive intensity integral on any added open annulus by analyticity. A maximizer exists by compactness. This brackets the unique half-energy threshold for full disks. Only the lower endpoint is needed to exclude smaller receivers.

Use f=900.9 Hz, ρ=0.0001 rad and c=299,792.458 km/s. Bounding sin ρ between ρ−ρ³/6 and ρ puts the monochromatic disk threshold between 883,338.61 and 883,338.62 km. Lower frequencies require larger disks. This proves the necessary radius for any pulse supported below that frequency in the cone. The upper endpoint is a statement about the optimal monochromatic profile. It cannot guarantee collection of a prescribed finite pulse.

## Independent checks and timing

Gauss–Legendre quadrature on the radial integral gives s≈1.6678729536384 at 8, 16 and 32 nodes. A separate complex plane-wave matrix uses 12 radial nodes and 24 azimuths on each disk. At the lower endpoint its first three squared singular values are about 0.500000, 0.088998 and 0.088998. Their full sum over all 288 modes is 0.695450. This calculation retains angular phases. The printed six-digit value 0.500000 cannot decide the strict inequality. The rational enclosure can.

Suppose a central controller needs **fresh** local contributions by a deadline 5/18 s after the earliest allowed sample. Even with instantaneous processing, signals at light speed can arrive only from within 83,275.69 km. The accessible disk can collect at most 0.6181% of the full pilot norm squared. This concerns a flat array with a central decision and this specific time budget. A prearranged pulse can lead the target by seconds. Distributed decisions, storing earlier data or using a small fraction of the pilot can change the engineering question. In particular the sinc model has tails and does not impose a sharp emission front.

A concentration fraction alone does not specify which directions the receiver can distinguish. The [four-pattern fit](Array.md) treats interference on a single disk for known coherent illumination. Testing the trigger still requires a time-domain detector and propagation of timing noise under the light-travel constraint.
