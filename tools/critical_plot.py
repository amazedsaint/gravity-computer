"""Render the two independent pump scans from the archived JSON.

Optional plotting dependency, tested with Matplotlib 3.10.8.
    python3 -m pip install matplotlib
    python3 tools/critical_plot.py
"""
import json
from math import isclose
from pathlib import Path
import sys

import matplotlib as mpl

mpl.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gravity_computer.diagnostics import screen_summaries

INK, SEA, CLAY = '#153845', '#006C70', '#AE4625'
GRID = '#CFDADF'
GRIDS = (8, 12, 16)
PUMPS = (0, 1, 10)


def measurements():
    scan = json.loads((ROOT / 'results/critical.json').read_text())
    base = json.loads((ROOT / 'results/pump.json').read_text())
    isolated = scan['refine32']
    assert [d['p'] for d in isolated] == [1500, 2000, 2500, 3000]
    maxima = []
    for d in isolated:
        assert d['n'] == 32 and d['rings'] == 24 and d['status'] == 'unresolved'
        sample, = [s for s in d['samples'] if s['t'] == .25]
        # Third radius in the archive is 3/8. Entries alternate min and max.
        out, inward = sample['spheres'][2][1::2]
        maxima.append((d['p'], out, inward))

    ports = {}
    for n in GRIDS:
        for p, key in zip(PUMPS, ('base', 'plus', 'ten'), strict=True):
            record = (base if p == 0 else scan)[f'{key}{n}']
            cfg = record['config']
            assert (cfg['n'], cfg['pump'], cfg['eps']) == (n, p, .01)
            assert not cfg['erase'] and not cfg.get('late') and cfg['polar'] == 'R'
            summaries = []
            for port in record['ports']:
                half, = [s['child'] for s in port if s['width'] == .5]
                summaries.append((half['projection'], half['relative']))
            report = screen_summaries(summaries, cfg['eps'])
            q1, q2 = (r.mixed for r in report.ports)
            assert isclose(q1, q2, rel_tol=1.e-5)
            ports[n, p] = (q1, report.worst_error)
    return maxima, ports


def main():
    maxima, ports = measurements()
    mpl.rcParams.update({
        'font.size': 7.5, 'text.color': INK, 'axes.labelcolor': INK,
        'xtick.color': INK, 'ytick.color': INK, 'axes.edgecolor': INK,
        'axes.linewidth': .55, 'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.major.size': 2, 'ytick.major.size': 0,
        'legend.frameon': False, 'legend.fontsize': 7,
        'legend.handletextpad': .4, 'legend.columnspacing': 1,
        'svg.hashsalt': 'critical', 'pdf.fonttype': 42,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(5.55, 2.9))
    fig.subplots_adjust(left=.108, right=.98, bottom=.27, top=.72, wspace=.42)
    for ax, title, sub in (
        (left, 'A    Isolated pump', 'Sampled sphere at r = 0.375, t = 0.25, n = 32'),
        (right, 'B    Half-width receiver', 'Both ports agree at this scale, t = 1.97'),
    ):
        ax.text(.5, 1.48, title, ha='center', weight='bold', size=9, transform=ax.transAxes)
        ax.text(.5, 1.35, sub, ha='center', size=7.1, transform=ax.transAxes)
        ax.grid(axis='y', color=GRID, linewidth=.5)
        ax.set_axisbelow(True)

    p, out, inward = zip(*maxima)
    left.set(xticks=p, xlim=(1410, 3090), ylim=(-.36, .11),
             yticks=[-.3, -.2, -.1, 0, .1], ylabel='Maximum expansion',
             xlabel='Pump strength p')
    left.axhline(0, color=INK, linewidth=.65)
    left.plot(p, out, 'o-', color=SEA, label='Outgoing', lw=1.1, ms=4)
    left.plot(p, inward, 's--', color=CLAY, label='Ingoing', lw=1.1, ms=4,
              markerfacecolor='white', markeredgewidth=1)
    left.legend(loc='lower center', bbox_to_anchor=(.5, 1.01), ncol=2)
    left.text(.4, -.345, 'Both sampled maxima are negative\nat p = 2500 and 3000. Collapse is unresolved.',
              transform=left.transAxes, ha='center', va='top', size=7)

    # Equally spaced groups are discrete pump settings, not a linear p axis.
    right.set(xticks=range(len(PUMPS)), xticklabels=PUMPS, xlim=(-.43, 2.43),
              yticks=range(6), ylim=(0, 5.05), ylabel='Signed response q  (×10⁻⁸)',
              xlabel='Pump setting p')
    for n, offset, color, marker in zip(GRIDS, (-.16, 0, .16), (INK, SEA, CLAY),
                                         ('o', 's', '^'), strict=True):
        right.plot([j + offset for j in range(len(PUMPS))],
                   [ports[n, p][0] * 1.e8 for p in PUMPS], marker,
                   color=color, ms=4.4, label=f'n = {n}')
    right.legend(loc='lower center', bbox_to_anchor=(.5, 1.01), ncol=3, handlelength=.9)
    start, end = (ports[16, p][1] for p in (0, 10))
    right.text(.44, -.345, 'Target q = 0.5 is off scale. At n = 16, worst\n'
               f'full relative error rises from {start:.2f} to {end:.2f}.',
               transform=right.transAxes, ha='center', va='top', size=7)
    fig.savefig(ROOT / 'paper/critical.pdf', metadata={'CreationDate': None})
    fig.savefig(ROOT / 'docs/critical.svg', metadata={'Date': None})
    svg = ROOT / 'docs/critical.svg'
    svg.write_text(''.join(line.rstrip() + chr(10) for line in svg.read_text().splitlines()))
    plt.close(fig)


if __name__ == '__main__':
    main()
