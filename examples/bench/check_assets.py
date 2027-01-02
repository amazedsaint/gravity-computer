"""Check the shipped Y-up GLB and SI traces with the standard library."""
import csv
import json
import math
from pathlib import Path
import struct

from reference import FIELDS, optics, rotor, simulate, sources, tips

ROOT = Path(__file__).resolve().parent


def check_glb():
    data = (ROOT / 'balance.glb').read_bytes()
    magic, version, size, length, kind = struct.unpack_from('<4sIII4s', data)
    if (magic, version, size, kind) != (b'glTF', 2, len(data), b'JSON'):
        raise ValueError('Expected a complete GLB 2.0 scene')
    nodes = json.loads(data[20:20+length])['nodes']
    by_name = {node['name']: node for node in nodes}
    moving = {nodes[i]['name'] for i in by_name['Rotor']['children']}

    def point(name, xyz, rotating):
        x, y, z = xyz
        if math.dist(by_name[name]['translation'], (x, z, -y)) > 1e-7:
            raise ValueError(f'Check position of {name}')
        if (name in moving) != rotating:
            raise ValueError(f'Check parent of {name}')

    for i, (x, y, mass) in enumerate(tips(0)):
        name = f'Tip_{i}'
        point(name, (x, y, 0), True)
        if not math.isclose(by_name[name]['extras']['mass_kg'], mass, abs_tol=1e-7):
            raise ValueError(f'Check mass of {name}')
    for side in ('plus', 'minus'):
        point('Source_'+side, sources[side], False)
    point('Vane_0', rotor['first_vane_center'], True)
    point('BallastShell', rotor['ballast_center'], True)
    point('Splitter', optics['splitter_center'], False)


def check_trace(filename, gravity):
    with (ROOT / filename).open(newline='', encoding='utf-8') as fp:
        rows = csv.reader(fp)
        if tuple(next(rows)) != FIELDS:
            raise ValueError(f'Check units in {filename}')
        for line, (record, actual) in enumerate(zip(rows, simulate(gravity), strict=True), 2):
            if record[:4] != list(map(str, actual[:4])) or len(record) != len(FIELDS):
                raise ValueError(f'Check state and time in {filename} line {line}')
            for raw, target, tol in zip(record[4:], actual[4:], (1e-13, 1e-15, 1e-19, 1e-14)):
                if not math.isclose(float(raw), target, rel_tol=1e-9, abs_tol=tol):
                    raise ValueError(f'Check dynamics in {filename} line {line}')


if __name__ == '__main__':
    check_glb()
    check_trace('reversal.csv', True)
    check_trace('gravity_off.csv', False)
    print('Checked the 3D model and both traces.')
