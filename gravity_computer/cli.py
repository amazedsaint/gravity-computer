"""Command line interface for the installed research SDK."""
from argparse import ArgumentParser
from dataclasses import asdict
import json

from . import head, pilot_array, spot, collector, suspension, pilot_clock, leveling, passband, dither, bright, line_budget, forward_bound
from . import __version__, add, balance, wave, packet as track_packet, from_energy, sample, shutter, wave_tree, crossings, read_margin


def main(argv=None):
    parser = ArgumentParser(prog='gravity-computer', description=__doc__)
    parser.add_argument('--version', action='version', version=__version__)
    cmds = parser.add_subparsers(dest='experiment', required=True)
    circuit = cmds.add_parser('add', help='audit a reversible unsigned sum')
    circuit.add_argument('a', type=int)
    circuit.add_argument('b', type=int)
    circuit.add_argument('--width', type=int, help='input bits, inferred if omitted')
    mirror = cmds.add_parser('balance', help='compare two fixed mirrors over four slots')
    mirror.add_argument('--wheel-urad', type=float, default=440.)
    mirror.add_argument('--reference-urad', type=float, default=433.436975)
    mirror.add_argument('--detector-skew', type=float, default=-.01, help='fraction, default -0.01')
    mirror.add_argument('--beam-skew', type=float, default=0., help='fraction, default 0')
    mirror.add_argument('--clip-first', action='store_true', help='limit each slot before averaging')
    packet = cmds.add_parser('wave', help='measure a prescribed 900 Hz packet at two children')
    packet.add_argument('--length-m', type=float, default=3.e10, help='flight distance in metres')
    packet.add_argument('--radius-m', type=float, help='receiving disk radius in metres')
    packet.add_argument('--half-time-s', type=float, help='window half duration in seconds')
    packet.add_argument('--clock-error-s', type=float, default=0., help='receiver delay in seconds')
    packet.add_argument('--seed', type=float, default=.68, help='initial magnitude from 0.646 to 0.714')
    path = cmds.add_parser('packet', help='follow the shape selected by Gaussian pumps')
    path.add_argument('arms', help='sequence of output arms, e.g. 1121')
    path.add_argument('--fixed', dest='alternate', action='store_false', help='repeat the same rolls')
    energy = cmds.add_parser('budget', help='bound the two links and four terminal norm ratios')
    energy.add_argument('--energy-j', type=float, default=4.77e18, help='per occupied slot')
    energy.add_argument('--frequency-hz', type=float, default=900.)
    energy.add_argument('--scale-m', type=float, default=1e9, help='angular Fourier cutoff pi/scale')
    energy.add_argument('--standard', action='store_true', help='use roll tangents 3 and 1')
    clock = cmds.add_parser('sample', help='read split detectors under opposite beam power ripple')
    clock.add_argument('--single', dest='paired', action='store_false', help='omit the early exposure')
    clock.add_argument('--skew-us', type=float, default=100.)
    clock.add_argument('--frequency-hz', type=float, default=100.)
    clock.add_argument('--ripple', type=float, default=.02)
    clock.add_argument('--phase-rad', type=float, default=0.)
    clock.add_argument('--exposure-us', type=float, default=0.)
    tree = cmds.add_parser('tree', help='bound symbol separation in a local cubic wave model')
    tree.add_argument('--energy-j', type=float, default=4.77e18, help='per incident channel')
    tree.add_argument('--frequency-hz', type=float, default=900.)
    tree.add_argument('--radius', type=float, default=.001, help='fractional Fourier radius')
    tree.add_argument('--depth', type=int, default=2, help='minimum graph distance')
    box = cmds.add_parser('shutter', help='bound illumination mismatch for rectangular exposures')
    box.add_argument('--skew-us', type=float, default=.8)
    box.add_argument('--width-us', type=float, default=2000.)
    box.add_argument('--ripple', type=float, default=.02)
    box.add_argument('--extra-tv', type=float, default=0.)
    two = cmds.add_parser('crossings', help='bound two signed fifth-order Einstein outputs')
    two.add_argument('--pump-j', type=float, default=2.862e19, help='combined energy of six pumps')
    two.add_argument('--frequency-hz', type=float, default=900.)
    two.add_argument('--radius', type=float, default=.001, help='fractional Fourier radius up to .001')
    read = cmds.add_parser('read', help='bound a shuttered latch at 300 K with mechanical motion')
    read.add_argument('--skew-us', type=float, default=.8)
    read.add_argument('--pointing-nrad', type=float, default=97.23, help='absolute allowance per spot')
    line = cmds.add_parser('line', help='size a moving-frame serial adder at 300 K')
    line.add_argument('--width', type=int, default=4, help='operand bits, at least four')
    line.add_argument('--words', type=int, default=1)
    line.add_argument('--skew-us', type=float, default=.8)
    line.add_argument('--pointing-nrad', type=float, default=97.23)
    probe = cmds.add_parser('forward', help='bound probe energy change and dark-port transfer')
    probe.add_argument('--pump-j', type=float, default=2.862e19)
    probe.add_argument('--frequency-hz', type=float, default=900.)
    probe.add_argument('--radius', type=float, default=.002)
    mount = cmds.add_parser('dither', help='predict mechanical leakage to a neighboring receiver')
    mount.add_argument('--frequency-hz', type=float, default=.005)
    mount.add_argument('--stiffness', type=float, default=.1, help='ground spring in N m/rad')
    mount.add_argument('--damping', type=float, default=1.)
    mount.add_argument('--rate', type=float, default=1.0001)
    mount.add_argument('--drive', type=float, default=.39269908169872414, help='peak command in rad')
    lit = cmds.add_parser('bright', help='bound cubic symbol transfer into illuminated receivers')
    lit.add_argument('--shift-m', type=float, default=3e7)
    lit.add_argument('--pump-j', type=float, default=1.431e19)
    lit.add_argument('--probe-j', type=float, default=1.431e19)
    lit.add_argument('--frequency-hz', type=float, default=900.)
    lit.add_argument('--radius', type=float, default=.002)
    stage = cmds.add_parser('leveling', help='budget static misalignment of seven torsion stations')
    stage.add_argument('--shift-um', type=float, default=2.)
    stage.add_argument('--tilt-urad', type=float, default=3.)
    stage.add_argument('--swap-mg', type=float, default=1.)
    stage.add_argument('--common-trim', action='store_true',
                       help='common rail tilt and fixed neutral spring compensation')
    band = cmds.add_parser('passband', help='bound energy interference after carrier averaging')
    band.add_argument('--seconds', type=float, default=1.)
    band.add_argument('--pump-j', type=float, default=1.431e19)
    band.add_argument('--probe-j', type=float, default=1.431e19)
    band.add_argument('--frequency-hz', type=float, default=900.)
    band.add_argument('--radius', type=float, default=.002)
    fiber = cmds.add_parser('suspension', help='predict swing and rocking of a suspended wheel')
    fiber.add_argument('--frequency-hz', type=float, default=1.44113)
    fiber.add_argument('--base-nm', type=float, default=1.)
    fiber.add_argument('--decay-per-s', type=float, default=.1)
    fiber.add_argument('--diameter-um', type=float, default=150.)
    fiber.add_argument('--swap-mg', type=float, default=1.)
    clocks = cmds.add_parser('pilots', help='combine four angular timing measurements')
    clocks.add_argument('--angle-mrad', type=float, default=1.)
    clocks.add_argument('--azimuth-deg', type=float, default=60.)
    clocks.add_argument('--patch-mrad', type=float, default=.1)
    clocks.add_argument('--delays-ns', type=float, nargs=4, metavar=('C','R0','R120','R240'))
    ray = cmds.add_parser('spot', help='trace a reflected ray from a moving hub')
    aperture = cmds.add_parser('collector', help='bound energy in a finite wave receiver')
    for command,values in [(ray, [('yaw-urad',9.723), ('x-um',1.), ('y-um',0.),
                                  ('tilt-x-urad',0.), ('tilt-y-urad',0.), ('incidence-deg',45.),
                                  ('aim-y-mm',0.), ('aim-z-mm',0.)]),
                           (aperture, [('radius-km',83000.), ('patch-mrad',.1),
                                       ('max-hz',900.9), ('fraction',.5)])]:
        for option,default in values:
            command.add_argument('--'+option,type=float,default=default)
    bracket = cmds.add_parser('head', help='calculate the torque of seven pairs of bracket masses')
    bracket.add_argument('--mass-g',type=float,default=500.)
    bracket.add_argument('--imbalance',type=float,default=1.)
    bracket.add_argument('--site',type=int,default=3)
    bracket.add_argument('--yaw-urad',type=float,default=0.)
    bracket.add_argument('--diameter-um',type=float,default=147.)
    array = cmds.add_parser('array',help='separate four coherent pilots on a circular receiver')
    array.add_argument('--size',type=float,default=.16)
    array.add_argument('--frequency-hz',type=float,default=900.)
    for sub in (circuit, mirror, packet, path, energy, clock, tree, box, two, read, line, probe,
                mount, lit, stage, band, fiber, clocks, ray, aperture, bracket, array):
        sub.add_argument('--json', action='store_true', help='emit machine-readable results')
    args = vars(parser.parse_args(argv))
    mode, structured = args.pop('experiment'), args.pop('json')
    try:
        if mode == 'add':
            run = add(**args)
            data = dict(result=run.result, bits=run.bits(), width=run.width,
                        gates=len(run.trace.gates), sources=len(run.trace.sources),
                        energy=asdict(run.energy), residual=run.energy.residual)
            summary = (f"Modal sum {run.result} ({run.bits()} in binary)\n"
                       f"{data['gates']} NAND gates, {data['sources']} paid pulses, "
                       f"energy residual {run.energy.residual:.3g}")
        elif mode == 'head':
            part = head(**args)
            data = asdict(part)
            summary = (f"Bracket torque {part.total_pnm:.6g} pN m, "
                       f"local {part.local_pnm:.6g}, other sites {part.other_pnm:.6g}. "
                       f"Glass {part.glass_mg:.6g} mg, clamp space {part.clamp_mm:.6g} mm")
        elif mode == 'array':
            response = pilot_array(**args)
            data = asdict(response)
            guard = response.affine_gain_upper
            bound = 'inconclusive' if guard is None else f'at most {guard}'
            summary = (f"Radius {response.radius_km:.6g} km, "
                       f"template gain at most {response.noise_gain_upper}, "
                       f"affine error gain {bound}")
        elif mode == 'spot':
            point = spot(**args)
            data = asdict(point)
            summary = (f"Spot ({point.horizontal_nm:.6g}, {point.vertical_nm:.6g}) nm, "
                       f"horizontal error {point.error_nm:.6g} nm")
        elif mode == 'collector':
            disk = collector(**args)
            data = asdict(disk)
            summary = (f"Fraction at most {disk.fraction_upper:.6g}, "
                       f"necessary radius {disk.required_radius_km:.6g} km, "
                       f"radial light time {disk.light_time_s:.6g} s")
        elif mode == 'suspension':
            swing = suspension(**args)
            data = asdict(swing)
            summary = (f"Modes {swing.low_hz:.6g} and {swing.high_hz:.6g} Hz, "
                       f"hub {swing.hub_nm:.6g} nm, rocking {swing.rock_urad:.6g} urad, "
                       f"dipole torque {swing.dipole_pnm:.6g} pN m, "
                       f"bare clearance {swing.clearance_mm:.6g} mm")
        elif mode == 'pilots':
            clock = pilot_clock(args['angle_mrad'],args['azimuth_deg'],args['patch_mrad'])
            data = asdict(clock)
            summary = 'Clock weights '+', '.join(f'{w:.6g}' for w in clock.weights)
            summary += f", error gain {clock.gain:.6g}"
            if args['delays_ns'] is not None:
                data['delay_ns'] = clock.delay(args['delays_ns'])
                summary += f", estimated delay {data['delay_ns']:.6g} ns"
        elif mode == 'leveling':
            guard = leveling(**args)
            data = asdict(guard)
            status = 'within allowance' if guard.within_allowance else 'inconclusive'
            summary = (f"Reserved {guard.reserved_pnm:g} pN m, remaining "
                       f"{guard.remaining_pnm:g} pN m ({status})")
        elif mode == 'passband':
            limits = passband(**args)
            data = asdict(limits)
            summary = (f"Filtered cubic interference at most {limits.relative_energy:.6g} "
                       f"of incident probe energy ({limits.energy_j:.6g} J)")
        elif mode == 'dither':
            response = dither(**args)
            data = asdict(response)
            summary = (f"Neighbor plate {response.plate_urad:.6g} urad, "
                       f"differential leakage {response.leakage_nrad:.6g} nrad without gravity")
        elif mode == 'bright':
            result = bright(**args)
            data = asdict(result)
            summary = (f"Smaller cubic change at most {result.probe_ratio:.6g} of the probe norm, "
                       f"{result.signal_ratio:.6g} of the pump difference")
        elif mode == 'line':
            budget = line_budget(**args)
            data = asdict(budget)
            verdict = 'sufficient' if budget.sufficient else 'inconclusive'
            summary = (f"{budget.wheels} wheels, {budget.writes} writes, {budget.hours:.3f} hours, "
                       f"guard risk at most {budget.guard_risk:.5g}, latch {verdict}")
        elif mode == 'forward':
            bound = forward_bound(**args)
            data = asdict(bound)
            summary = (f"Forward interference ceiling {bound.relative_energy:.6g} of probe energy, "
                       f"smaller cubic dark-port gain at most {bound.smaller_gain:.6g}")
        elif mode == 'crossings':
            bound = crossings(**args)
            data = asdict(bound)
            summary = (f"Fifth-order ceiling on smaller gain {bound.smaller_gain:.6g}, "
                       f"unity needs at least {bound.unity_j:.6g} J in six pumps")
        elif mode == 'read':
            value = read_margin(**args)
            data = dict(signed_lower=value, threshold=10., sufficient=value >= 10)
            verdict = "sufficient" if value >= 10 else "inconclusive"
            summary = f"Conditional signed latch lower bound {value:.6f} ({verdict})"
        elif mode == 'tree':
            bound = wave_tree(**args)
            data = asdict(bound)
            if bound.per_channel is None:
                summary = "Outside sufficient range. No separation bound."
            elif bound.per_channel == 0 and bound.strength:
                summary = f"Per-channel ceiling log10 ratio {bound.log10_per_channel:.6g}"
            else:
                summary = (f"Separation ceilings per channel {bound.per_channel:.6g}, "
                           f"binary group {bound.joint_binary:.6g}")
        elif mode == 'shutter':
            value = shutter(**args)
            data = dict(mismatch_ppm=value)
            summary = f"Relative illumination mismatch at most {value:.6f} ppm"
        elif mode == 'budget':
            bound = from_energy(**args)
            data = asdict(bound)
            summary = ("Outside sufficient range. No transfer bound." if bound.link is None else
                       f"Sixteen-ray norm ceilings per link {bound.link:.6g}, "
                       f"per terminal {bound.terminal:.6g}")
        elif mode == 'sample':
            value = sample(**args)
            data = dict(target=value, target_volts=value*.0517)
            summary = f"Static sampled target {value:.6f} ({value*.0517:.6f} V)"
        elif mode == 'balance':
            reading = balance(**args)
            data = asdict(reading)
            summary = ("Static optical model, oriented slots " +
                       ", ".join(f"{v:.3f}" for v in reading.slots) +
                       f"\nTarget {reading.target:.3f} ({reading.target_volts:.6f} V)")
        elif mode == 'packet':
            reading = track_packet(**args)
            data = asdict(reading)
            summary = ("Principal widths in pump radii " +
                       ", ".join(f"{w:.6f}" for w in reading.widths) +
                       f"\nRound overlap {reading.round_overlap:.6f}, "
                       f"log norm ratio {reading.log_norm_ratio:.6f} before carrier coupling")
        else:
            reading = wave(**args)
            data = asdict(reading)
            summary = (f"Prescribed wave overlap {reading.overlap:.6f}, phase {reading.phase_rad:.6f} rad\n"
                       "Child magnitudes " + ", ".join(f"{v:.6f}" for v in reading.child_magnitudes) +
                       (" (inside band)" if reading.inputs_in_band else " (outside band)") +
                       f"\nQuadrature difference {reading.quadrature_difference:.3g} at {reading.nodes} nodes")
    except ModuleNotFoundError as exc:
        if exc.name not in ('numpy', 'scipy'):
            raise
        parser.error("install the transport extra with pip install '.[transport]' from a checkout "
                     "or install the downloaded wheel with '[transport]' appended to its path")
    except (ValueError, ArithmeticError) as exc:
        parser.error(str(exc))
    if structured:
        print(json.dumps(dict(version=__version__, experiment=mode, parameters=args,
                              result=data), allow_nan=False, sort_keys=True))
    else:
        print(summary)
