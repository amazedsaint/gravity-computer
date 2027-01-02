"""A one-axis SI reference for a gravity balance. Uses only Python 3.10+."""
import argparse
import csv
import json
import math
from pathlib import Path

scene = json.loads(Path(__file__).with_name('scene.json').read_text(encoding='utf-8'))
rotor, sources, optics = (scene[key] for key in ('rotor', 'sources', 'optics'))
constants, solver = scene['constants'], scene['solver']
G, I, K = (constants[key] for key in ('G', 'Izz', 'kappa'))
C = 2 * constants['damping_ratio'] * math.sqrt(K * I)
L = optics['effective_lever']


def tips(theta):
    for k, m in enumerate(rotor['tip_kg']):
        a = theta + 2 * math.pi * k / rotor['tip_count']
        r = rotor['orbit_radius']
        yield r * math.sin(a), r * math.cos(a), m


def loads(state):
    masses = sources['kg_by_state_plus_then_minus'][state]
    return zip((sources['plus'], sources['minus']), masses)


def torque(theta, state, gravity=True):
    """Return gravitational torque only, positive clockwise, in N m."""
    if not gravity:
        return 0.
    return G * math.fsum(
        m * M * (X*y - Y*x) / ((X-x)**2 + (Y-y)**2 + Z*Z)**1.5
        for (X, Y, Z), M in loads(state) for x, y, m in tips(theta))


def potential(theta, state):
    return -G * math.fsum(m*M/math.dist((x, y, 0), pos)
                          for x, y, m in tips(theta) for pos, M in loads(state))


def equilibrium(state):
    """Independent static check on the root near zero."""
    lo, hi = -1e-4, 1e-4
    for _ in range(60):
        mid = (lo + hi) / 2
        if torque(mid, state) > K * mid:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def step(q, w, state, dt, gravity):
    def rhs(x, v):
        return v, (torque(x, state, gravity) - C*v - K*x)/I
    a, b = rhs(q, w)
    c, d = rhs(q + dt*a/2, w + dt*b/2)
    e, f = rhs(q + dt*c/2, w + dt*d/2)
    g, h = rhs(q + dt*e, w + dt*f)
    return q + dt*(a+2*c+2*e+g)/6, w + dt*(b+2*d+2*f+h)/6


def simulate(gravity=True, dt=None, sequence=None):
    if dt is None:
        dt = solver['dt']
    q, w = solver['initial_theta'], solver['initial_speed']
    interval, span = solver['sample_seconds'], solver['stage_seconds']
    steps = round(interval / dt)
    if steps < 1 or not math.isclose(steps*dt, interval) or span % interval:
        raise ValueError('Subdivide the sample interval and stage exactly.')
    for stage, state in enumerate(sequence or solver['sequence']):
        # Two rows at an exchange show the load change at continuous q,w.
        for elapsed in range(0, span+1, interval):
            if elapsed:
                for _ in range(steps):
                    q, w = step(q, w, state, dt, gravity)
            yield (stage*span+elapsed, stage, state, elapsed, q, w,
                   torque(q, state, gravity), L*math.tan(2*q))


FIELDS = ('time_s', 'stage', 'state', 'elapsed_s', 'theta_rad', 'speed_rad_s',
          'gravity_Nm', 'spot_m')


def check(rows):
    def near(a, b, tol):
        if not abs(a-b) <= tol:
            raise ValueError(f'{a} outside {b} +/- {tol}')

    ref = scene['acceptance']
    if [r[2] for r in rows if r[3] == 0] != ['null', 'A', 'B', 'null']:
        raise ValueError('Unexpected reversal order')
    if len(list(tips(0))) != 8 or len(list(loads('A'))) != 2:
        raise ValueError('Need eight tips and two sources')
    for (X, Y, Z), _ in loads('A'):
        # Minimum distance to the entire circular orbit.
        if math.hypot(math.hypot(X, Y)-rotor['orbit_radius'], Z) <= (
                rotor['tip_radius'] + sources['radius']):
            raise ValueError('A test mass intersects the swept tip envelope')
    near(math.dist(optics['mirror_hit_neutral'], optics['splitter_center']) +
         math.dist(optics['splitter_center'], optics['detector_face_center']), L, 1e-12)
    for state, sign in [('null', 0), ('A', 1), ('B', -1)]:
        t = torque(0, state)
        near(t*1e12, sign*ref['A_neutral_pNm'], ref['torque_tolerance_pNm'])
        eps = 1e-6
        near(t, (potential(-eps, state)-potential(eps, state))/(2*eps), 1e-17)
    for before, after in zip(rows, rows[1:]):
        if before[1] != after[1]:
            if before[0] != after[0] or before[4:6] != after[4:6]:
                raise ValueError('Discontinuous swap')
    _, a, b, end = [r for r in rows if r[3] == solver['stage_seconds']]
    for row, sign in [(a, 1), (b, -1), (end, 0)]:
        near(row[4]*1e6, sign*ref['A_settled_urad'], ref['angle_tolerance_urad'])
        near(row[4], equilibrium(row[2]), 1e-11)
    near((a[7]-b[7])*5e8, ref['spot_half_difference_nm'], ref['spot_tolerance_nm'])
    near(abs(a[7]-b[7])*1e9, ref['spot_separation_nm'], ref['spot_tolerance_nm'])
    for other, row in zip(simulate(dt=solver['dt']/2), rows, strict=True):
        near(other[7], row[7], 1e-12)
    for row in simulate(gravity=False):
        near(row[7], 0, 1e-15)
    for row in simulate(sequence=['null', 'null']):
        near(row[7], 0, 1e-15)
    print('PASS: geometry, signed torque, potential, swap, settling, refinement, gravity off, sham')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path)
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--gravity-off', action='store_true')
    args = parser.parse_args()
    if args.gravity_off and args.check:
        parser.error('--check includes its own gravity-off run')
    rows = list(simulate(gravity=not args.gravity_off))
    if args.check:
        check(rows)
    if args.csv:
        with args.csv.open('w', newline='', encoding='utf-8') as fp:
            writer = csv.writer(fp, lineterminator='\n')
            writer.writerow(FIELDS)
            writer.writerows(rows)
    print('time_s state  angle_urad  spot_nm')
    for t, _, state, elapsed, q, w, tau, spot in rows:
        if elapsed == solver['stage_seconds']:
            print(f'{t:6} {state:>5} {q*1e6:11.6f} {spot*1e9:9.4f}')
