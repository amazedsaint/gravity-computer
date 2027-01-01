# Can a depleted optical pump restore two signed waves?

A phase-sensitive optical amplifier is a candidate for the **restoration stage** of a wave gate. Its pump can supply real energy at twice the signal frequency. There are three separate tasks. A mixer must first produce the NAND-dependent seed. A regenerator must return its phase and amplitude to tolerance. The resulting fields must then operate two more gates. The experiments below support individual steps. The one-stage calculation is a deduction for an ideal model, independent of the reported experiments.

## From coupled waves to an energy budget

[Jankowski et al., *Temporal Simultons in Optical Parametric Oscillators*, equations 1a–b](https://arxiv.org/pdf/1707.04611v1#page=1) use power-normalized signal and pump envelopes, with a quarter-cycle phase shift included in the pump convention. [Jankowski et al., *Quasi-static Optical Parametric Amplification*, equations 1a–b](https://arxiv.org/pdf/2104.07928v2#page=2) include phase mismatch, relative group delay and dispersion. Set those terms and loss to zero. Write the latter paper's envelopes as Aω = s and A₂ω = i b. Absorb the coupling constant into the propagation coordinate z. For degenerate three-wave mixing the two signal waves occupy the same mode.

    s′ = b conjugate(s)       b′ = −s²
    P = |s|² + |b|²           C = Im(s² conjugate(b))

Both P and C are conserved. The two power derivatives cancel, and the derivative of s² conjugate(b) is 2|s|²|b|² − |s|⁴, which is real. P is power in this normalization. For pulses, integrate power over time to obtain energy. In the absence of relative delay and dispersion each temporal slice evolves separately, so a correct peak can coexist with a distorted pulse.

For real s(0) = a > 0 and b(0) = B > 0 define R = √(a²+B²) and v = asinh(B/a) − Rz. Direct substitution gives the real output S and residual pump b.

    S = R sech(v)             b = R tanh(v)
    u = exp(−v) = a exp(Rz)/(R+B)
    S/R = 2u/(1+u²)          b/R = (1−u²)/(1+u²)

Changing the sign of a reverses S and leaves b unchanged. With a = 0 the classical signal remains zero. With B = 0 the same equations give second-harmonic generation, S = a sech(az) and b = −a tanh(az). A real pump treated as constant instead gives exponential growth of one signal quadrature and decay of the other. That approximation fails as soon as depletion matters.

The rational functions match the [reversible SDK rotation](PumpedSDK.md) **in the variable u**. In a fixed waveguide both u and R depend on a. The amplifier alone preserves the sign of the seed. It cannot replace the arithmetic producing that sign. Its pump energy, any additional phase reference, unused coupler outputs and losses must all appear in the physical budget.

## A limit on one ideal stage

Can one stage simultaneously cancel both first-order seed errors while providing gain? Hold the initial pump amplitude and phase and the propagation distance fixed. Work about the real amplified quadrature. Define Eᵣ as the fractional amplitude response to a fractional input change and Eᵢ as the phase response to a small input phase change. In formulas Eᵣ = (a/S) ∂S/∂a and Eᵢ = ∂ arg s(z)/∂ arg s(0). Conjugation symmetry decouples these two directions at a real trajectory.

Differentiating the explicit real solution gives the first line below. For the second, perturb the initial signal by a small angle δ. Conservation of C gives C = 2a²Bδ to first order and the field equation gives ∂z arg s = −C/|s|². Integrate along the real trajectory using ∂z(b/S²) = 1 − 2R²/S².

    Eᵣ = (a² + bB + a²bz)/R²
    Eᵢ = 1 − 2a²B ∫ from 0 to z S(w)⁻² dw
       = a²(1 − Bz + Bb/S²)/R²
    B Eᵣ + b Eᵢ = (b+B)(a²+bB−b²)/S²

Suppose both responses vanish at z > 0. If b = −B, power conservation gives S = a. Otherwise the last identity requires a²+bB = b². Combining this with Eᵣ = 0 gives b = −a²z and Bz+a²z² = 1, since b = 0 would force a = 0. The real solution would then require

    tanh(Rz) = R(B−b)/(R²−Bb) = Rz,

impossible for Rz > 0. **Exact first-order cancellation in both directions therefore precludes net signal gain in this one-stage model.** Even at complete pump depletion, b = 0, Eᵣ = a²/R² remains positive. This result allows small nonzero sensitivities, extra stages, other interactions and different pump controls.

A lossless balanced split into two outputs of magnitude at least a requires |S| ≥ √2 a before the splitter. A stage with |S| = a would leave only a/√2 at each port. These power checks precede any assessment of phase, timing, mode matching or noise.

## What has been demonstrated?

| Primary measurement | Consequence for a gate experiment |
|---|---|
| [Jankowski et al., Figure 3e](https://arxiv.org/pdf/1909.08806v1#page=4) measured 50% second-harmonic conversion with 60 fJ input pulses in periodically poled lithium niobate. | Test the unseeded harmonic channel before adding a phase-sensitive seed. Device-specific pulse energies cannot be inferred from dimensionless amplitudes. |
| [Jankowski et al., Section 3C](https://arxiv.org/pdf/2104.07928v2#page=5) report pump depletion above 60% with only about 15% measured conversion to the signal at high energies. They attribute the difference to parasitic second-harmonic generation of the pump. Their gain measurement used amplification of fluctuations. | Measure useful coherent power in the correct signal mode separately from missing pump energy. Run a zero-seed control to quantify spontaneous output. |
| [Guo et al., Figures 1–3](https://arxiv.org/pdf/2107.09906v1#page=2) combine harmonic generation, a directional coupler and degenerate parametric amplification. A poling defect changes the energy transfer direction. The [published experiment](https://doi.org/10.1038/s41566-022-01044-5) reports switching energies down to 80 fJ. | This is evidence for integrating nonlinear sections and routing. An intensity-dependent choice of output port is different from simultaneously supplying two valid phase-coded children. |
| [Slavík et al., abstract](https://doi.org/10.1038/nphoton.2010.203) report amplitude and phase noise reduction on binary phase-encoded communications signals. [Han et al., Figure 4 and discussion](https://arxiv.org/pdf/2303.12406v2#page=6) report phase compression with amplitude broadening in a four-phase fiber experiment. | Measure both quadratures. Track the recovered carrier, auxiliary pumps, timing and independent phase drift. The two communication systems use different encodings and hardware. Neither result gives a worst-case bound for this quadratic model. |
| [Baranikov et al., Figures 3–4](https://arxiv.org/pdf/2005.04802v1#page=5) demonstrate a polariton NOR operation and use an additional pumped transistor to restore the output photon energy. They report sufficient power for fan-out. [Ballarini et al., Figure 3](https://doi.org/10.1038/ncomms2734) demonstrate a propagating polariton signal switching a second site. | Separate a power estimate from a measured cascade. Require both children to operate together, with the original controls excluded from their interaction regions. |

A direct test would seed the two logical phases independently, sweep both quadratures, and preselect the couplings, clock, output modes and detector gains. Record the complex waveforms and residual pumps after each section. Replace the laboratory seed with the physical NAND mixer, split the output and run all 16 parent and child operand combinations. Include erased inputs, blocked branches, and a direct-launch control for each child. A successful optical device would establish a material-wave implementation. Deriving a corresponding interaction in vacuum gravity remains a separate research question.

## A separate route with a trained readout

[Vandoorne et al., *Experimental demonstration of reservoir computing on a silicon photonics chip*](https://doi.org/10.1038/ncomms4541), in the sections on Boolean operations with memory and nonlinear readout, report a passive 16-node interferometric network. They measured 11 nodes for a 10,000-bit input stream. Square-law photodetection supplied a nonlinearity, and a computer formed the trained weighted sum offline.

This suggests a separate experiment on recorded waveforms. Train one fixed readout on selected launch conditions and evaluate it on held-out amplitudes, delays, resolutions and input sequences. Include a detector-only baseline. Even a linear superposition aL + bR with signs a,b yields the mixed term 2ab Re(L conjugate(R)) after square-law detection. Such a classifier could succeed without any nonlinear interaction in the propagation medium. Report prediction error and memory depth separately from physical gate restoration and fan-out.
