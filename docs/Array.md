# Can one disk read four clocks?

Point a receiver at a bright timing pulse. Even if the other three transmitters are silent, a second channel can report 74% of the first channel's amplitude. The waves come from different directions, but over a small enough disk they look much alike.

There is a way to tell them apart. Record the **complex field**, keep the relative phase across the disk and fit all four patterns together. At 900 Hz a disk of radius 79,602 km catches just 0.56% of one specified pulse's squared amplitude. Recovering four coefficients can multiply field error by a factor of 85.79. Estimating a delay that varies across the patterns calls for a different calibration.

[Resize the disk](../examples/head.html) · [SDK](../SDK.md#separate-four-pilots) · [Independent quadrature](../experiments/resonance/array_check.py) · [Results](../results/array.txt)

## Choose the illumination

The [timing calculation](Arrival.md) needs the values of an affine function of direction at four independent points. If the timing pulses alone illuminate a plane, can four complex readings per frequency supply that information? Assume their unperturbed spectra, phases and angular shapes are known. Work with the [flat scalar field norm](Collector.md). A physical detector response and a conversion from this norm to its noise are still needed.

Write p for the transverse part of a unit direction n=(p,−√(1−|p|²)). Take α=0.000999 and r=α/10. Use a disk of radius r in p about each of four centers αcⱼ. The central c₀ is zero. The three others have length one at angles 0°, 120° and 240°. The disks are disjoint. Illumination is constant in transverse wave vector k=(2πf/c)p on each disk. This choice differs from equal weighting in solid angle. The outer edges extend to |p|=1.1α. The model prescribes these pilots separately from the target and treats the first-order delay law as given on their support.

Let K=2πfr/c. Give each circular spectrum constant amplitude 1/(√π K), hence unit squared norm. Take the two-dimensional inverse Fourier transform with factor 1/(2π). On a disk of physical radius R use position Rx, |x|≤1, and multiply the field by R to preserve its norm. Write s=KR. Angular averaging of the exponential gives J₀ and integrating in radius gives the column

    Hⱼ(x) = s/(2√π) exp(10is cⱼ·x) 2J₁(s|x|)/(s|x|).

The last ratio is one at the origin. With amplitudes q, the measured field is Hq plus error. A detector matched only to the central column reports ⟨H₀,Hq⟩/‖H₀‖². To see its bias compute the matrix of all pairwise inner products.

## How much error does inversion cost?

For κ=10|cᵢ−cⱼ| integrate over the angle of x again. The entry is

    gκ = 2 ∫₀ˢ J₁(u)² J₀(κu) du/u.

Put d=g₀, b=g₁₀ and h=g(√300). A vector of ring amplitudes of sum zero with the pole off has eigenvalue d−h. In the remaining two-dimensional space use the pole and the unit common ring vector. Their matrix has diagonal d,d+2h and off-diagonal √3 b. The four eigenvalues are therefore

    d−h, d−h, d+h−√(h²+3b²), d+h+√(h²+3b²).

The worst additive field error in the least-squares solution is multiplied by the reciprocal square root of the smallest eigenvalue. Both the input field error on the disk and the four coefficient errors use Euclidean norms, integrated in the field case. With s=0.15 the naive leakage |b|/d is 0.744144. The smallest eigenvalue exceeds 0.00013586887. A four-channel fit removes deterministic leakage for exact templates.

### A rational certificate

For a check independent of Bessel quadrature, average two plane waves over independent uniform unit disks U,V. Their difference has offset κ along a unit vector e. Expanding J₀ and integrating radius gives, for z=s²/4,

    gκ = Σₙ (−1)ⁿ Mₙ zⁿ⁺¹ / [(n!)² (n+1)]
    Mₙ = E |κe+U−V|²ⁿ
       = Σⱼ binom(n,j)² (κ²)ⁿ⁻ʲ binom(2j+2,j+1) / [(j+1)(j+2)].

To derive the moment, identify the plane with the complex numbers. Expand a power and its conjugate. Angular averaging kills unequal powers. Each surviving disk moment E|U|²ⁱ is 1/(i+1). For U−V the resulting sum over i of binom(j,i)²/[(i+1)(j−i+1)] reduces by binomial convolution to the last factor above.

For s≤2 the pointwise radius is less than 20 and z≤1. After n=86 the alternating terms decrease, so the omitted entry is bounded in magnitude by 400⁸⁷/[(87!)² 88]. A four by four matrix of such errors shifts any eigenvalue by at most four times that amount. The [SDK](../gravity_computer/array.py) uses rational arithmetic for decimal s, floors square roots at spacing 10⁻²⁰, subtracts the rounding allowance in the eigenvalue and rounds the inverse gains upward at spacing 10⁻⁸. Displayed field integrals and distances are approximate.

## The delay varies inside a patch

The leading forward phase acts to first order by multiplication by an affine function a(n) after removing a known common frequency factor. Subtract the unperturbed field. Assume equal unit pilots with a common phase. Let qᵢ=a(nᵢ) at the four centers. For v=p/α define

    t = (1−√(1−α²|v|²))/(1−√(1−α²))
    w₀ = 1−t,     wⱼ = (t+2v·cⱼ)/3     for j=1,2,3.

The weights sum to one and reproduce n because the three ring vectors sum to zero and their outer products sum to 3/2 times the identity. Thus a(n)=Σwᵢqᵢ throughout the disks. For each column Bᵢ transform the sum of all four spectra weighted by wᵢ. Take any orthonormal basis Q for the columns of H. The four readings are Q* times the observed field. Calibrate with D=Q*B and solve for q. This uses the spatial variation of the phase even though there are only four unknowns.

Here is a sufficient test for invertibility. On disk j put Δv=U/10 and Δt=t−|cⱼ|². With eⱼ the jth coordinate vector,

    |w−eⱼ|² = (4/3)Δt² + (2/3)|Δv|².

Rationalizing the square roots gives |t−|v|²|<10⁻⁶ for |v|≤1.1. Each E|Δv|²=0.005. Summing E[(|v|²−|cⱼ|²)²] over all disks gives 0.03+4×0.0001/3 from the linear and quadratic parts. Its square root is below 0.174. Adding 0.000002 covers the t correction on four disks. Consequently Σ E|w−eⱼ|²<0.232². Plancherel bounds the operator norm of B−H by 0.232.

For small apertures retain the cancellation across each patch. The norm of each mean residual is at most √(4/3) × 0.005001 < 0.0058. After removing the central phase, the exponential differs from one by at most s|U·x|, of root mean square at most s/2. Cauchy–Schwarz over four disks bounds the sum of these contributions by 0.232s. Multiplying by s/(2√π) and the square root of the collecting area gives

    ε = min(0.232, s(0.0232+0.232s)/2)
    σmin(D) ≥ σmin(H) − ε.

The second inequality follows by applying the triangle inequality to every unit input. The right side is positive for the examples below. The last two columns bound error gains for constant amplitudes and calibrated affine delays respectively. The delay bound applies after division by the known phase factor.

| s | Radius at 900 Hz (km) | Single fraction d | Amplitude gain ≤ | Affine gain ≤ |
|---:|---:|---:|---:|---:|
| 0.15 | 79,602 | 0.005609 | 85.79065902 | 136.86854445 |
| 0.50 | 265,340 | 0.060580 | 4.44990175 | 5.26526226 |
| 1.00 | 530,680 | 0.220828 | 2.16804246 | 2.99719241 |

Numerically integrating the two disks in angle and squared radius gives affine gain 82.71964 at s=0.15. For test coefficients (1,2,3,4), calibrating with Q*H gives maximum absolute error 0.0443904. Using Q*B gives less than 10⁻¹³ on the same synthetic data, a consistency check. The aperture grids use n by 4n points and the illumination grids n/2 by 2n for n=8,16,24. The last two resolutions agree on D*D to within 10⁻¹¹ at all three sizes.

## Why knowledge of the pulse matters

Suppose a bounded linear complex reading on a finite aperture rejects *every* profile in an open angular patch at one frequency. Its representing square-integrable kernel has compact support and is integrable. Its Fourier transform is real analytic on the transverse plane. Rejection of the entire patch forces this transform to vanish there, hence everywhere by continuation. Such a reading also rejects the desired signal. This excludes exact linear separation for arbitrary unknown profiles. The four known columns avoid that requirement.

A disk of radius 80,000 km can select concentric subdisks with s=0.15 from 899.1 to 900.9 Hz. The rim light time is 0.26685 s, about 0.011 s shorter than the 5/18 s exposure. Frequency selection can require future samples. This comparison alone supplies no causal trigger. A real timing experiment needs isolated pilots or a joint fit to the target, calibration of the regular scattering term, phase and noise budgets, and a causal processing scheme. A scalar field fit supplies neither the detectors nor a method to prepare the pulses.

## What sets the phase tolerance?

For a small delay in seconds, a monochromatic field changes by a factor −i2πf times the delay to first order. Consider a calibration run at zero true delay. Suppose the phase of each launched patch is wrong by a constant of magnitude at most δ radians. Even if the four errors add coherently, their combined field error after subtracting the nominal pilots is at most 4√d δ. This follows from |exp(iδ)−1|≤|δ| and the triangle inequality. At s=0.15, √d<0.075 and the calibrated gain is below 137. At 900 Hz the spurious delay vector therefore has norm at most

    137 × 4 × 0.075 × δ / (2π × 900) seconds.

To keep this contribution below 1 ns, δ≤1.37 × 10⁻⁷ rad suffices. This is an illustrative instrument specification. It ignores detector noise and phase fluctuations inside a patch. The [sinc exposure](Arrival.md) has a much smaller systematic scale in its particular energy comparison.

There is an ambiguity no increase in radius can fix. A common launch offset in seconds contributes exactly the same phase derivative as a constant propagation delay, since the four weights sum to one. At one frequency even a common unknown phase can mimic this delay. A reference tied to the target or a decision rule insensitive to common time shifts is necessary to interpret the common component. Merely separating the directions cannot establish an absolute time of flight.
