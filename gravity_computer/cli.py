"""Command line interface for the installed research SDK."""
from argparse import ArgumentParser
from dataclasses import asdict
import json

from . import __version__, add, balance, wave, packet as track_packet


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
    for sub in (circuit, mirror, packet, path):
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
