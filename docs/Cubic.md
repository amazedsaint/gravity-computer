# One frequency, two phase-conjugating receivers

**Seven incident packets suffice for two nonzero fifth-order radiation terms at the original central frequency.** Each receiver uses the actual radiation from the same three-wave source and two local pumps. At one mixing event the complex signal is conjugated. Two events restore the sign of its phase dependence. The output level is the obstacle. This construction transmits a continuous variable. It does not restore a logical bit.

[Explore separation and diffraction](../examples/cubic.html) · [All-delay proof](CubicBound.md) · [Exact arithmetic](../results/cubic_exact.txt) · [Tabletop test](Mixer.md)

~~~text
                 S + H − D  →  R
                 one incident signal D
                 two source pumps S,H
                         │
                  shared radiation
                ╱                  ╲
   local pumps U₋S,U₋H         local pumps U₊S,U₊H
         subtract R                    subtract R
             │                             │
            U₋R                           U₊R
~~~

The arrows represent terms in the retarded vacuum Einstein expansion about flat space. No data-dependent routing, prescribed gain, decoding or independent copies of the link occur in that expansion.

## Why the placement of the third wave matters

Consider the competing pole of the [seven-input calculation](EnergyBounds.md#where-does-a-competing-route-open). It uses two shared leaves and a fresh receiver wave. For **fixed smooth compact spectra** and a common receiver translation X of the fresh leaves and readout, its contribution is O(|X|⁻ᴺ) for every N. This holds throughout the specified caps of radius 0.0123, for the trees containing that pole.

To prove this, fix the three leaves in the pole and the output. Call the four-vector sums of the other two shared leaves A and the other two fresh leaves B. Each pair sum has rank four. Their central signed velocity separations exceed 1.4 and 1.9 respectively for the indicated masks (use the pair containing one high and one low parent wave and the two high fresh waves). Even a lower bound of one suffices. Push forward these pairs to smooth compact densities and eliminate B by conservation. The receiver phase contains exp(i A·X). Integrate by parts in A along X as many times as desired. The pole is independent of A and is a finite-order distribution in the fixed triple, since its sum is also submersive. Differentiating the remaining phase there costs at most a fixed power of |X|. Other denominators stay smooth because the two exceptional masks cannot be in the same tree. This conclusion is nonuniform in the spectra. Moving the fresh pump back to the source changes the experiment.

## Build a cubic source and two identical rotated receivers

Use lab covectors (k₀,p), phases exp(i k·X) and metric diag(−1,1,1,1). The future ray goes along −p/k₀. Use positive-frequency carriers

    S = (1,  3/5, 4/5, 0)       H = (1, −3/5, 0, 4/5)
    D = (1,  3/5, 0, 4/5)       R = (1, −3/5, 4/5, 0).

All are null and S+H = D+R. Every real field includes the conjugate half. Choose the screen vector e as z for S,R and y for H,D at the centers. Off center project the same seed onto the perpendicular plane and normalize. Let f = n × e with n = p/k₀. Set P = ee−ff, X = ef+fe and h± = (P ± iX)/2. The unit circular polarization in plus/cross coefficient norm is √2 h+.

At receiver σ = ±1 take Uσ to send the triad (e_D,f_D,n_D) to (σ f_R,−σ e_R,n_R). Thus Uσ D = R exactly, and the rotated circular basis at that port picks up a factor −1. Use the rotated screens for its pumps and output. In the child-centered phase convention each selected term has the five signed external inputs

    −S, −H, D, Uσ S, Uσ H       with sum Uσ R.

The two output spatial centers are (−0.424,−0.768,0.480) and (0.856,0.192,−0.480). Both have frequency one. The rotation describes the physical directions of fresh waves. No element rotates the incoming link.

At a spatial support radius r ≤ 0.001, all 24 nontrivial proper denominators except the intended subtotal have absolute square above 0.2, by bounding each variation with 2mr Σ|qμ| + 4m²r² for m leaves. Of 7,183 net signed counts through order five, the target alone reaches each band. The nearest other center is at least 0.16 away in maximum component norm, larger than 10r. A fifth-order count with five distinct labels leaves no room for repeated inputs. These facts are checked with [rational arithmetic](../experiments/resonance/cubic_exact.py).

## Exact local response

Use the [harmonic Einstein recursion](Resonance.md#from-the-metric-to-the-source) with three labels. Its output is the numerator before the outgoing wave integral. On h+,h+,h− for S,H,−D the h+ component at R is

    V = −31679/30600 + i 644/255,     |V| = 4913/1800.

The opposite helicity vanishes. All four choices of the test leg give the same four-tensor contraction. Unit plus/cross norm doubles the cubic coefficient. In the two-stage term the first residual is conjugated. Inserting its full tensor in the second residual gives at the pole the unit-normalized coefficient

    F = −4 |V|² ≈ −29.79947

on both sides, with zero opposite helicity. Gauge parts decouple by the harmonic constraint and the on-shell gauge argument in [FinitePackets](FinitePackets.md), using two other waves at the cubic vertex. The [numerical check](../tests/test_cubic.py) also evaluates the complete five-leaf recursion with the internal inverse replaced by ±1 and takes half the difference. With complex amplitudes the data factor is D times the conjugates of the two source pumps times the two fresh pump amplitudes. Thus the net phase includes both pump sums with opposite signs. This identity does not cancel diffraction or propagation phase.

### A uniform bound over all screens

For any two positive and two negative external null momenta in this noncollinear scattering configuration, write s = −(S+H)², t = (S−D)² and u = (H−D)², so s = t+u. Boost to the center of momentum. At unit center-of-momentum frequency put x = tan(θ/2), d = 1+x². The two incoming directions are ±z, the outgoing directions ±(2x/d,0,(1−x²)/d). Use e = y throughout. The nonzero contractions in h units with first sign positive are

| Signs in order S,H,−D,−R | Coefficient | At unit frequency |
|---|---|---|
| ++−− | s³/(4tu) | d²/x² |
| +−+− | t³/(4su) | x⁶/d² |
| +−−+ | u³/(4st) | 1/(x²d²) |

Reverse all signs by conjugation. To verify all angles, multiply through by x² d⁸. Two moving polarization tensors cost at most d⁴ in the denominator, four derivatives at most d⁴, and at most one proper inverse contributes −1/4, d/(4x²) or d/4. The cleared polynomials have degree at most 20. Exact equality at 21 positive rational nodes for all eight sign choices proves the identity. The residual has degree two in overall frequency. Lorentz covariance modulo gauge and unitary changes of external screens transfer the norm bound to the lab.

For unit polarizations double these entries. Viewed as a matrix from the two incoming polarization indices to the two outgoing indices, the equal-helicity entries have magnitude M = s³/(2tu). The mixed block has row and column sums (t³/(2su)+u³/(2st)) ≤ M by t⁴+u⁴ ≤ s⁴. The operator norm is M. Contraction with a unit D therefore gives the same upper bound.

## What actually arrives at separated centers?

Use a width ε and signed spatial offsets εx. Give all seven incident halves and the output test the spectrum π⁻³ᐟ⁴ ε⁻³ᐟ² exp(−|x|²/2) χ(|x|), with a smooth cutoff in [0,1] equal to one through 8 and zero from 9. Use r = 9ε ≤ 0.001. Place both receivers at the same time τ = 10/ε² and spatial centers

    −τ n_R + σ (10/ε) e_R.

Translate their two fresh waves and tests accordingly. The centers are spacelike separated by twenty inverse widths. The excess of spatial distance over τ tends to 5 dimensionless units, while the source length scale 1/ε diverges. No light signal sent at the exact source center event can arrive at either center event. The retarded field can arrive from other points of the extended source. The packets have spatial tails. This is a scattering computation, without a compact device or a claim of strict spacelike isolation of all fields.

Test the frequency-weighted output against the indicated circular spectrum. With P the signed source subtotal near −R and ρ = |P_space|, the symbol is B + F/[ρ²−(P₀−i0)²]. The phase is exp(iP·Xσ). The smooth part costs O(ε⁵). Put l = (P₀+ρ)/ε. The negative-frequency half of the pole gives 1/[2ρ ε(l−i0)]. Its oscillatory integral gives 2πi times evaluation at zero in the limit τ ε → ∞. The outer factor is −iπ. This follows by Fourier inversion of the time step against smooth compact densities. Each triple sum has full rank, so the total offsets and l are smooth independent scaled coordinates near the centers. The remaining phase converges smoothly by

    ρ + n_R·P_space = |P_perp|²/(ρ − n_R·P_space).

The 18 spatial measures, six normalized spectra, four total deltas and one pole give 18−9−4−1 = 4 powers of ε. The [all-delay estimate](CubicBound.md) proves a uniform upper bound C r⁴ even for arbitrary L² inputs. The following witness proves this exponent sharp.

Let Q have as its first four rows the derivative of the six-leaf sum including the reflected test in the 18 spatial coordinates. Its last row differentiates P₀−n_R·P_space. Let W give the transverse components of the spatial subtotal deviation in the R screen and Σ = W Π Wᵀ with Π the orthogonal projection onto ker Q. The Gaussian limiting integral without the cutoff, divided by ε⁴, is

    C₀ = π² F π⁻⁹ᐟ² (2π)¹³ᐟ² / √det(QQᵀ)
    Cσ = C₀ ∏ⱼ exp[−b² λⱼ vⱼ²/(2(1+iTλⱼ))] / √(1+iTλⱼ).

Here T = τ ε² = 10, b = 10 and λⱼ, vⱼ are the eigenvalues of Σ and the components of the offset unit vector in its eigenbasis. Take each root continuously from one. This is the characteristic integral of exp(−iT |Wx|²/2 + iσb (Wx)₁) on the 13-dimensional tangent fiber. Direct one-dimensional quadrature gives about 274.89+97.30i and 261.46+89.98i. The exact determinant is 981471744/390625. Schur elimination gives 1 < λⱼ < 1.4 and 5000 < |C₀| < 6000. Hence the Gaussian factor has magnitude at least exp(−1/2)/√197. The discarded Gaussian mass is bounded by the 14-dimensional tail past radius 8, less than 10⁻⁷. This changes the constant by less than 0.0006. Both compact-packet limits have magnitude **greater than 200**. The reversed-delay limit vanishes.

The [finite-width control](../experiments/resonance/cubic_packets.py) solves the five exact shell equations by Newton correction, evaluates the composed tensor and checks it against the full mixed coefficient at sampled points. It integrates the retarded minus advanced response using a Gaussian control variate. Four scrambled Sobol runs each use 64 points. At ε = 0.0001 the [sample estimates](../results/cubic_packets.txt) are 275.33+98.09i and 262.10+90.31i after width normalization. This is a numerical check on the shell discontinuity. For a separation of one inverse width the [finite-delay calculation](Forward.md#finite-delay-at-a-fixed-angle-crossing) includes the principal value and regular contribution. The large diffraction-distance example still needs its own finite-width evaluation.

## When the parent is still emitting

The [two-crossing bound](Crossings.md) uses the full intermediate field with six finite pumps. It controls both receivers at any delay, including overlapping pulses. The following separate comparison asks how efficient the receivers would be if their input were supplied as a free wave.

## Energy and the choice of signal

If S is the signal, only S and R have a nonzero y direction cosine, both 4/5. In a closed four-port energy-momentum ledger with these exact directions, the sum of their energies is fixed by y momentum. More generally the four changes satisfy ΔS = ΔH = −ΔD = −ΔR. A seed at D instead allows both D and R to grow by draining S and H. This is a kinematic permission. It requires no assumption that any resonant amplitude equations remain valid for large fields. With angular errors bounded by δ in the y component, the balance of S+R may change by up to (2δ E_total + c|ΔP_other,y|)/(4/5) for total energy bounded by E_total on each side. Include emitter recoil and every omitted channel in the last term.

For a **free supplied link** within 3r of D and pumps within r of S,H, bound the smaller amplitude ratio of two outputs to this link. Test the output within 5r. In the [crossing pair estimate](EnergyBounds.md) use S,H together and the reflected output with the link. Their direction gaps exceed 1.63. The smaller radii are r and 3r. The invariant bounds give M < 5.7. With N(a) = ‖ |k₀| a ‖₂ this gives the one-receiver coefficient

    3π² M r² / [1.63 (1−r)² (1−3r)] < 110 r².

For L = c/(2πf), E₀ = π² c⁴L/G and combined energy E of four fresh pumps, the smaller ratio is at most 110 r² E/(4E₀). This upper bound gives both receivers access to the entire link. It does not postulate a splitter. At 900 Hz and r = 0.001 a ratio of one in both cubic terms requires at least **2.30 × 10⁵⁴ J**. A reference size L/r gives 2GE/(c⁴ L/r) about 718. Supplying this energy over L/(rc) ≈ 0.177 s would require a mean 1.30 × 10⁵⁵ W before generation losses. The comparison does not impose an upper size or prove collapse. The perturbative result cannot be extrapolated to a functioning machine at that energy.

For ε = 0.0001 the illustrated delay is about 49.1 hours and transverse separation 10.6 million km. The packet frequency spread scale is 0.09 Hz. A single 900 Hz phase error of 0.04 rad corresponds to 7.07 µs. A full implementation would have to control the two source pump phases and four local pump phases, generate and absorb radiation, maintain the screen and mode profile, restore amplitude, and allow a history record to escape. No NAND or repeated operation is demonstrated.
