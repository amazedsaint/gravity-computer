# Can a hanging wheel stay in place?

A wheel is supposed to turn about a fixed vertical line. Suspend it by a single fiber and it can also swing like a pendulum. Put a weight below the wheel and the assembly can rock about the hub. Which motion is large enough to change a bit?

For a candidate 150 µm fiber, **a 1 nm horizontal shake of the upper clamp at 1.44113 Hz moves the hub by 86.13 nm** in a linear model. The motion of the wheel's own heavy side during a smooth write is much smaller. The suspended wheel also changes how we should set the zero of the spring. A correction for a rigidly tilted axis can cause errors when applied to a freely hanging wheel.

[Sweep the two modes](../examples/suspension.html) · [SDK](../SDK.md#shake-the-upper-clamp) · [Beam and clock calculations](../results/suspension.txt)

## Fit a fiber into one station

~~~text
 height above hub             side view

      0.25 m             reference sphere, radius 50 mm
      0.20 m             bottom of sphere
                         space for the clamp
      0.154 m       Y →  upper end, slope fixed
                         │  loaded fiber
         0 m        X →  hub ───────────── 100 mm to a tip
                          ╲
                           ╲   rigid spindle, tilt θ
     −0.75 m                ●  lower ballast at X + Hθ
~~~

The [eight-tip wheel](Mounts.md) carries alternating 450 g and 50 g spheres of radius 20 mm. Use a 2 kg solid reference sphere of axial inertia 0.002 kg m² and a lower spherical shell of radii 80 and 100 mm. The shell supplies the missing spin inertia 0.00268 kg m². Its mass m is 0.486316 kg. With height H=0.75 m below the hub the rotor mass M, first moment P and transverse inertia J are

    M = 2+m,     P = mH,     J = 0.010+0.00032+0.00268+mH².

These are SI values. The first term in J is half the orbital spin inertia because the tips are equally balanced around the two horizontal axes. Use a massless rigid spindle and arms in this calculation. The reference and upper support have their own supports. This is a suspension test for the rotor, with actuator, structural mass, contact and optical effects still to be added.

For a solid circular fiber of loaded diameter d and length L use measured effective shear modulus G under tension T=Mg, where g=9.80665 m/s². In the torsion model K=πGd⁴/(32L)=10⁻⁵ N m/rad. Eliminating d using tensile stress σ=4T/(πd²) gives

    L σ² = G T²/(2πK).

This is a design constraint. With assumed G=31 GPa and 20 mm of space reserved below the reference, L≤180 mm requires σ≥1.2765 GPa. A hypothetical 1 GPa working limit would require L≥293 mm. No choice of diameter meets both limits for this uniform round fiber. A different material, support location or load path changes the test.

At d=150 µm the loaded length is 154.073 mm and the bare clearance is 45.927 mm. The axial stress is 1.380 GPa. For an assumed tensile modulus E=72 GPa the linear strain estimate is already 1.92%. At 161 µm the fiber would run 4.49 mm into the reference. These numbers size a coupon test. They do not qualify a material. Measure the loaded torsional stiffness, tensile creep, clamp strength and loss under twist. Dimensional change and stress effects on stiffness must be included in that measurement.

## The two transverse coordinates

Consider one horizontal direction. Let Y be the upper clamp displacement, X the hub displacement in the laboratory and θ the small angle of the downward spindle toward positive X. The other horizontal direction obeys the same equations. Approximate the fiber as massless over the swing band. For slope v at distance z down the fiber, put B=Eπd⁴/64, ℓ=√(B/T) and c=ℓ tanh(L/(2ℓ)). Minimize

    ½ ∫₀ᴸ [B(v′)² + T v²] dz,
    v(0)=0,   v(L)=θ,   ∫₀ᴸ v dz = X−Y.

A fixed upper end and a clamped connection to the moving spindle impose these slopes. The minimizer is the sum of

    θ sinh(z/ℓ)/sinh(L/ℓ)
    + (X−Y−cθ)/(L−2c) × [1−cosh((z−L/2)/ℓ)/cosh(L/(2ℓ))].

The first term solves the homogeneous equation, the second supplies a constant right hand side. They are orthogonal in the energy by integration by parts. Add the gravitational energy of the lower shell. The result and the kinetic energy are

    V = k(X−Y−cθ)²/2 + hθ²/2
    k = T/(L−2c),    h = Pg + Tℓ coth(L/ℓ)
    2Tkin = M X′² + 2P X′θ′ + J θ′².

For q=(X,θ), the corresponding mass and stiffness matrices are

    M₀ = [ M   P ]       S = [  k      −kc    ]
         [ P   J ]           [ −kc    h+kc²  ].

The determinants are MJ−P²>0 and kh>0. Use viscous drag γM₀ on velocities relative to the translating base, γ=0.1 s⁻¹ as a test value. For harmonic motion at s=2πif,

    q/Y = e₁ − s² [S+s(s+γ)M₀]⁻¹ M₀ e₁.

At zero frequency the hub follows the clamp. In the absence of drag, det(S−ω²M₀)=0 gives modes in (0.550844,0.550845) and (1.441129,1.441130) Hz. The [rational calculation](../experiments/suspension_bounds.py) encloses both roots. The bend length ℓ is just 0.271 mm. A [second calculation](../experiments/suspension_check.py) integrates the bending and tension energies of cubic Hermite elements, clusters nodes near the ends and eliminates internal degrees of freedom. The largest frequency errors for 16, 64, 256 and 512 elements are about 4.47 × 10⁻⁴, 1.91 × 10⁻⁶, 7.69 × 10⁻⁹ and 4.82 × 10⁻¹⁰ Hz. This tests condensation within the massless beam model.

## How swing turns into torque

Transfer one milligram between opposite tips. The mass dipole has magnitude D=2 × 10⁻⁷ kg m. Write n=(sin w,cos w) for its horizontal direction at yaw w, and nᵥ=(cos w,−sin w) for the tangent. Use vectors X, θ for both horizontal directions. To first order in transverse motion the extra kinetic and potential terms are D X′·n′ and Dg θ·n. Lagrange's equations add

    transverse forcing     −D (n″, g n)
    yaw torque             −D (X″ + g θ)·nᵥ.

The acceleration and weight terms must be added with phase. At rest with a vertical upper clamp, θ=−Dg n/h and X−Y=cθ. The 0.54733 µrad lean follows the dipole. Its dot product with nᵥ vanishes, so the static weight produces no yaw torque in this isotropic model.

For a shake perpendicular to the neutral dipole, the harmonic yaw torque at 1.44113 Hz and 1 nm is 1.66633 pN m. The rocking amplitude is 0.12952 µrad. A critically damped, fixed-base torsion mode responds with amplitude |τ|/[K(1+2300ω²)], here only 0.000884 nrad. A direct optical pickup of hub motion could be much larger. At a 9.723 nm pointing allowance, coupling more than about 11.3% of this displacement into a spot consumes the entire allowance. An upper limit on twist alone cannot certify a detector.

There is a further check on that yaw estimate. If yaw responds, the moving dipole drives the transverse coordinates in return. Linearize about the leaned equilibrium at neutral. In the transverse direction tangent to the dipole define Z=S+s(s+γ)M₀ and b=D(s²,g)ᵀ. A yaw displacement δw changes the transverse coordinates by −Z⁻¹b δw. Differentiating the tangent in the torque also gives a restoring term from the equilibrium lean. The two contributions add the following impedance to the yaw equation.

    ΔZyaw = D²g²/h − bᵀ Z⁻¹ b

At zero frequency the two terms cancel exactly because (S⁻¹)₂₂=1/h. Leaving out the lean would create a spurious static spring. The SDK reports only the dipole drive through the bare yaw response. Feedback through the loaded optical and electrical apparatus remains unmodeled.

With a viscous equilibrium bath at 300 K, the position covariance is kBT S⁻¹. The respective rms values are 5.11 pm and 34.0 prad. These are instantaneous estimates. The ideal white bath has no ordinary acceleration and cannot be substituted into the deterministic torque formula pointwise.

## Follow a write through the suspension

At fixed base set l=−Dg S⁻¹e₂. Subtract the instantaneous equilibrium l n from q. Let vⱼ be mass-normalized mode vectors with squared frequencies λⱼ and νⱼ=√(λⱼ−γ²/4). Start at equilibrium at rest. For |w′|≤0.01 rad/s and |w″|≤0.002 rad/s², the magnitude of n″ is at most 0.0021 s⁻². Each residual mode is forced by at most

    Fⱼ = 0.0021 |vⱼᵀ(D e₁ + M₀ l)| + 0.01 γ |vⱼᵀM₀ l|.

Integrate the absolute impulse exp(−γt/2) sin(νⱼt)/νⱼ and its derivative using unit sine and cosine bounds. The displacement, speed and acceleration bounds are

    Qⱼ = 2Fⱼ/(γνⱼ),    Vⱼ = (2Fⱼ/γ)(1+γ/(2νⱼ)),
    Aⱼ = Fⱼ + γ Vⱼ + λⱼ Qⱼ.

Project back using absolute components. Include |l₁| × 0.0021 in the hub acceleration. Equilibrium tilt contributes no yaw torque. [Rational intervals](../results/suspension.txt) give tracking errors below 0.9 nm and 10 nrad, and **dipole torque below 0.030 pN m** throughout any such smooth motion. This is conditional on the deterministic slew and linear transverse model. It excludes other loads and gyroscopic effects.

For an independent example drive a critical reversal from −π/8 to +π/8 with w=π/8−(π/4)(1+t/τ) exp(−t/τ), τ=√2300 s. Integrating the laboratory equations for 320 s gives sampled peak dipole torque about 6.47 × 10⁻⁵ pN m. It is small because the write is slow compared with both modes. A sine near resonance gives quite a different result.

## A spring correction that can cause a failure

A [rigidly tilted axis](Leveling.md#can-a-fixed-spring-adjustment-rescue-the-bit) requires a fixed correction. Does a tilted upper clamp impose the same angle? With top slope β, the homogeneous slope solution gains β sinh((L−z)/ℓ)/sinh(L/ℓ). At equilibrium for a centered wheel,

    X−Y = c(β+θ),     hθ = Tℓ β/sinh(L/ℓ).

Here L/ℓ exceeds 560. The spindle hangs almost vertically. At 60 µrad of top tilt the hub lies about 9.23 µm from the rigid prediction, and the ballast about 54.23 µm from it. Survey the actual axes.

The [frozen-geometry control](../results/suspension.txt) uses vertical stations, alternating 2 µm horizontal offsets, the same mass transfer, a 300 K yaw bath and timed mean optical currents. It retains the intersite field and omits all transverse dynamics. With zero weight correction all 80 writes pass. Installing the spring offset for a rigid +60 µrad tilt spoils 28 writes. The opposite offset spoils 36. Removing mutual gravity at zero correction spoils 36. This tests the consequences of using the wrong zero. No moving suspension is certified by those counts.

## Bench decision

Test an inert rotor in a rated containment fixture after load qualification. Record the clamp, hub and ballast positions independently, then apply horizontal sinusoidal motion on each axis through both predicted modes. Start at subnanometre amplitudes and compare complex displacement, tilt and yaw with the sensor noise. Resolve the roughly 0.016 Hz resonance width with steps near 0.002 Hz and wait several 20 s amplitude decay times at each point. Repeat with balanced and reversed trim. Tip the upper clamp separately while monitoring the lower spindle. Measure how much of each motion enters the optical difference. Reject the model if the measured poles, damping or static slopes cannot reproduce the calibration data.

The full apparatus still needs loaded arms, a spindle, clamps and actuators with measured gravity, bending and noise. The [moving mirror experiment](Moving.md) couples both transverse axes to the seven yaw assemblies and the optical spots for a balanced rotor. A dipole, gyroscopic terms and measured support reactions still need a joint test.
