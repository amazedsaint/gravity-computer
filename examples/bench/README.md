# Build a virtual torsion balance

**Task for the 3D agent.** Build an interactive, single-wheel gravity experiment. A user exchanges two fixed weights. Their gravitational pull turns a suspended wheel by a few microradians. A mirror on the wheel moves a laser spot across a split detector. Compute the motion from the masses and positions, then compare it with the predictions below. Deliver an editable scene, a working simulation, the recorded time series and a pass or fail report for every control.

The experiment asks whether a local change in mass produces the expected twist. It has no motor, logical bias, other stations or automatic reset. A successful run validates a reduced simulation. Physical testing of the apparatus and a powered handoff between gates are separate experiments.

![View of the eight-tip balance with a separate pair of copper test masses, optical readout and suspended spindle](bench.png)

## Start here

Download [balance.glb](balance.glb) for a simulator or [balance.blend](balance.blend) for Blender. The preview shows the wheel above the deck. Select the WholeStand camera in Blender to see the ballast below it. Compare the [reversal trace](reversal.csv) with the [gravity-off trace](gravity_off.csv). Both files contain calculated values.


To delegate the build, send the [agent prompt](PROMPT.txt) with this document and the files beside it. Use [scene.json](scene.json) for dimensions, masses and timing. It contains all physical inputs and a separate group of suggested dimensions for the stand. [reference.py](reference.py) is a standard-library Python solver. [build_blender.py](build_blender.py) generates the editable geometry in Blender 4.3 and exports a GLB. You can also implement the specification directly in another engine.

~~~sh
python3 reference.py --check --csv run.csv
python3 reference.py --gravity-off --csv control.csv
python3 check_assets.py
blender -b --factory-startup --python-exit-code 1 --python build_blender.py -- output --render
~~~

Run from the directory containing these files. The asset check compares the saved traces with fresh integrations and verifies the positions and parenting of key parts in the GLB. The Blender command needs a fresh background process. Omit the final render option to skip the still image. A prepared GLB or Blender file is a **static starting scene**. Bind the solver to its rotor and detector as described below. The CSV is for comparison only.

## 1. Fix the frame before placing any parts

Use metres, kilograms, seconds and radians internally. All coordinates in the construction tables below are in **millimetres**. The JSON already uses SI units. Use a right-handed frame. Viewed from above, +X points right, +Y points up the page and +Z points toward the viewer. Put the origin on the spindle in the plane of the tip centres.

Positive θ turns clockwise as viewed from +Z. In a conventional right-handed engine rotate the entire Rotor group by **−θ about Z**. In a Y-up engine map a design point (x,y,z) to (x,z,−y) and rotate by −θ about Y. The GLB exporter has already made that change. Apply it only once.

~~~text
                  +Y                     Side view, heights in mm
                   ●                     clamp       +175.312
             ○     |     ○                  │
               \   |   /    + seat         │ fibre
          ● ───── hub ───── ●   +X       post top     +33.200
               /   |   \    − seat       mirror hit   +30
             ○     |     ○               tip centres    0
                   ●                         │ spindle through deck
           ● 450 g    ○ 50 g              ballast     −750
~~~

Use four groups with origins at the world origin. **Fixed** includes the stand, fibre and both test masses. **Rotor** contains every part that turns, including the mirror and ballast. **Optics** holds the fixed laser, plate and detector. **RayGuides** contains optional lines for showing the light path. Keep fixed parts out of the rotor hierarchy.

## 2. Assemble one suspended wheel

| Part | Design geometry in mm | Behaviour |
|---|---|---|
| Eight tips | Sphere radius 20, centres at radius 100, z = 0 | Number 0 through 7 clockwise from +Y. Even tips are 450 g, odd tips 50 g. All have the same exterior radius. |
| Hub and spokes | Hub radius 8 from z = −4 to 0. Eight radial spokes of radius 1.3 | Rigid visual links. Pivot at (0,0,0). |
| Glass post | 1 × 1 square on axis from z = 0 to 33.2 | Rigidly fixed to the hub. |
| Four mirror vanes | First box spans x = −0.2 to 0, y = 0.5 to 7.2, z = 26.8 to 33.2. Copy at three further quarter turns. | The face at x = 0 reflects the beam. Include all four vanes for balance. |
| Fibre | Diameter 0.147, bottom (0,0,33.2), top (0,0,175.3120575) | Lower end twists with the post. Upper end is clamped. Model torsion analytically. |
| Spindle and ballast | Radius 2 shaft to the upper surface of a shell centred at (0,0,−750). Outer radius 100, inner radius 80. | The shell weighs about 486.316 g. A solid-looking mesh may represent the exterior. |

The long ballast hangs **below** the bench. Provide an opening around the shaft and at least 850 mm of space below the tip plane. The suggested stand is 480 × 400 mm with a 24 mm square opening. Its feet reach z = −935 mm. Show the complete suspension in one view and a close view of the wheel in another.

Constrain translation, roll and pitch. Integrate exactly one rotational degree of freedom. The supplied spin inertia already includes the tips, glass and trimmed ballast. The hub, shaft and arms have no additional inertia in this approximation. Disable automatic mass estimation, joint friction, sleeping, collision impulses and engine damping for the rotor. Earth gravity tensions the fibre but gives no yaw moment about a vertical axis.

## 3. Install the two stationary sources

Both are spheres of radius 20 mm, held from an independent support. Their centres never move. A swap changes the internal masses without changing their outer dimensions. Use visible labels for the insert masses.

| Source | Centre in mm | Null | A | B |
|---|---|---:|---:|---:|
| Source_plus | (84, 35, 45) | 250 g | 300 g | 200 g |
| Source_minus | (84, −35, 45) | 250 g | 200 g | 300 g |

Their lowest points are at z = 25 mm. The tips reach z = 20 mm. Keep the 5 mm vertical clearance even when their outlines overlap in plan view. Show the fixture as a separate support. Exchanging a weight must apply no angular impulse to the wheel.

## 4. Solve the motion

Use double precision for the state and forces. For each of the eight tips and each of the two sources calculate one Newtonian contribution. Capital coordinates refer to a source of mass M. Lowercase coordinates refer to a tip of mass m. Convert distances to metres first.

~~~text
G = 6.67430 × 10⁻¹¹ m³ kg⁻¹ s⁻²
a = θ + kπ/4
x = 0.100 sin(a)           y = 0.100 cos(a)
r² = (X−x)² + (Y−y)² + Z²
τpair = G m M (Xy−Yx) / (r²)^(3/2)
τg = sum of all 16 signed contributions
~~~

The tangent to increasing θ is (y,−x,0). Dotting the force with this tangent gives the clockwise torque above. If the engine computes a conventional cross product, use the negative Z component. Use either the analytic sum or pairwise forces, never both.

| Parameter | Value |
|---|---:|
| Axial inertia I | 0.023 kg m² |
| Torsion constant κ | 1.0 × 10⁻⁵ N m/rad |
| Assumed damping ratio ζ | 1 |
| Viscous coefficient c = 2ζ√(Iκ) | 0.0009591663 N m s/rad |

~~~text
dθ/dt = ω
dω/dt = (τg(θ) − κθ − cω) / I
~~~

Advance the coupled state with classical fourth-order Runge–Kutta, evaluating the torque at every substep. Use a fixed 0.25 s simulation step, independent of render frames. Accumulate simulated seconds, take complete steps and interpolate only the display. Critical damping is a simulator setting. The real fibre loss has yet to be measured.

Only the 16 source-to-tip pairs contribute to τg. The frame, optics, surrounding room, moving glass and other stations contribute no gravitational torque in this test. In the gravity-computer SDK, the matching neutral quantity is **head(imbalance=0.2).local_pnm**. Its total includes six other stations.

## 5. Turn the angle into a reading

| Item | Neutral location in mm | Orientation |
|---|---|---|
| Laser exit | (58, 4, 30) | Send light along −X. Suggested wavelength 1064 nm, waist radius 1 mm. |
| Mirror hit | (0, 4, 30) | Normal initially +X, rotates with wheel. |
| Beam splitter | (32, 4, 30) | Ideal thin plane with normal (1,1,0)/√2. Transmit the incident ray and fold the returning +X ray toward −Y. |
| Split detector face | (32, −14, 30) | Face toward +Y. Divide at x = 32 mm. Positive displacement is toward +X. |

The return path is 32 mm to the splitter and 18 mm to the detector. Use the ideal optical lever reading **s = 0.050 tan(2θ) metres**. A positive 1 µrad test rotation gives +100 nm. Report the spot relative to the neutral detector centre. This point-pivot approximation neglects the small change of hit position on the offset face. If you ray trace the actual surfaces, show that result separately and compare it with the analytic reading.

The laser path in the model is a visual guide for infrared light. Show a magnified detector inset with a fixed zero and a horizontal scale of −500 to +500 nm. Do not attempt to infer nanometres from rasterized pixels. An exaggerated ghost rotor is optional. Label its scale, retain the true rotor and keep all magnification out of the solver.

## 6. Run the experiment

Start at θ = ω = 0. Hold each state for 960 simulated seconds, about 20 times √(I/κ). The complete sequence lasts 3840 s. Switch the masses only at the stage boundaries. Carry angle and velocity continuously across each switch. Record the endpoint before switching.

| Time in s | State during interval | Expected final angle | Expected final spot |
|---|---|---:|---:|
| 0–960 | Null | 0 µrad | 0 nm |
| 960–1920 | A | −3.403 µrad | −340.3 nm |
| 1920–2880 | B | +3.403 µrad | +340.3 nm |
| 2880–3840 | Null | 0 µrad | 0 nm |

Provide play, pause, single step, reset, A, B, null, gravity on/off, a full automatic run and CSV export. Include a real-time mode and a 120× mode. At 120× the run lasts 32 wall seconds. Plot θ and s against simulated time. Display the two source masses, elapsed time, signed gravitational torque and the difference between the last two settled readings.

Record every 2 simulated seconds. Use columns **time_s, stage, state, elapsed_s, theta_rad, speed_rad_s, gravity_Nm, spot_m**. Duplicate the timestamp at each swap to capture both sides. The gravitational torque can jump. Angle, speed and spot position cannot.

## 7. Acceptance tests

1. At θ = 0, A gives −34.03247 pN m and B gives +34.03247 pN m within 0.001 pN m. Null gives zero within the same tolerance. Gravitational torque at equilibrium still balances the spring.
2. Every endpoint agrees with the table within 0.002 µrad and 1 nm. The signed half-difference (sA−sB)/2 is −340.3 nm. The absolute separation is about **681 nm**, within 1 nm.
3. Repeat from rest with only pair gravity disabled. Keep the spring, damping and readout active. All four readings must stay within 1 nm of zero. Repeat with a sham exchange of equal 250 g inserts. Any reversal signal fails the control.
4. Halve the time step to 0.125 s. Compare the two traces at identical simulated times. The maximum spot discrepancy must stay below 0.001 nm. Changing frame rate or playback rate must not change the computed trajectory.
5. Inspect a top view and a full-height side view. Check the axis, tip order, fixed seats, spindle opening and that the detector follows the reflected beam. Report any intersecting fixtures or clipped beams.

The tolerances test software agreement. They are not measured noise floors. The support structure, ideal optical routing and critical damping are illustrative choices. This model omits swing, tilt, electrostatics, thermal noise, optical forces and guide reactions. The proposed loaded fibre would see about 1.44 GPa nominal tensile stress. Physical construction requires independent qualification of the suspension, containment, alignment and force controls.
