"""Replay the offline conversion lab with Node.js and check it against the SDK."""
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gravity_computer.transport import CONTROLS, G0, propagate, received, score


def replay():
    page = (ROOT / 'examples/conversion_lab.html').read_text(encoding='utf-8')
    limits = re.search(r'id="cycles"[^>]*min="(\d+)" max="(\d+)" step="1"', page)
    if not limits or tuple(map(int, limits.groups())) != (3, 128):
        raise ValueError("Expected a slider covering 3 to 128 cycles")
    for branch in (0, 1):
        if not re.search(fr'data-branch="{branch}"[^>]*>Branch {branch}<', page):
            raise ValueError(f"Missing label for branch {branch}")
    # Execute the very same pure functions as the page, omitting its DOM code.
    script, marker, _ = page.split('<script>', 1)[1].partition('// Interface and graph rendering')
    if not marker:
        raise ValueError("Cannot separate the numerical code from the interface")
    script += """
const scores = profiles.map((_, b) =>
  Array.from({length:126}, (_, i) => simulate(b, i+3).map(arm => arm.errors)));
console.log(JSON.stringify({profiles, scores, frequency, intervals, gains}));
"""
    return json.loads(subprocess.check_output(['node', '-'], input=script, text=True))


def main():
    js = replay()
    if (js['frequency'], js['intervals']) != (1024, 4096):
        raise ValueError("Unexpected clock or integration grid")
    np.testing.assert_allclose(js['gains'], (G0, 1), atol=1e-15, rtol=0)
    actual = np.asarray(js['scores'])
    reference = np.empty((2, 126, 2, 2))
    for branch, controls in enumerate(CONTROLS):
        pulse = propagate(*controls, steps=1024)
        params = js['profiles'][branch]
        np.testing.assert_array_equal(params['areas'], controls)
        for field in ('A', 'C'):
            np.testing.assert_allclose(params[field], getattr(pulse, field), atol=1e-13, rtol=0)
        for i, cycles in enumerate(range(3, 129)):
            reference[branch, i, :, 0] = score(pulse, pulse, cycles)
            clock = np.linspace(-cycles / 1024, cycles / 1024, 4097)
            for j in (0, 1):
                target, field = received(clock, pulse, pulse, j, cycles)
                # Normalize both norms to the unit target as in the pulse scan.
                reference[branch, i, j, 1] = (
                    np.linalg.norm(G0 * field - target) / np.linalg.norm(target)
                )
    np.testing.assert_allclose(actual, reference, atol=1e-12, rtol=0, equal_nan=False)
    np.testing.assert_array_equal(actual < .04, reference < .04)
    delta = np.max(np.abs(actual - reference))
    print(f"Checked {actual.size} arm scores across two profiles, 3 to 128 cycles, "
          f"and two amplitude targets. Maximum absolute difference {delta:.3e}.")
    print("All decisions agree at the strict 4% limit.")


if __name__ == '__main__':
    main()
