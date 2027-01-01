"""Validate the pump table, then independently rerun representative grid points."""
from pathlib import Path
import numpy as np

from directional import bounds
from strong_pump import STRENGTHS, solve, source_grid

ARCHIVE = Path(__file__).resolve().parents[2] / "results" / "strong_pump.txt"


def main():
    table = np.loadtxt(ARCHIVE, skiprows=1).reshape(5, len(STRENGTHS), 8)
    assert np.isfinite(table).all()
    assert (table[:, :, 0].T == [16, 24, 32, 48, 64]).all()
    assert (table[:, :, 1] == STRENGTHS).all()
    assert (np.diff(table[:, :, 2], axis=1) > 0).all()
    assert (np.diff(table[:, :, 7], axis=1) < 0).all()
    assert (table[:, :, 3] >= 1).all()
    assert (table[:, :, 4] <= 2e-12).all()
    assert (table[:, :, 5] > 0).all() and (np.diff(table[:, :, 5], axis=0) < 0).all()
    assert table[-1, :, 5].max() < 3e-4
    assert np.allclose(table[:, :, 6], 1-table[:, :, 2], atol=1e-8, rtol=0)
    assert (table[:, :, 6] < table[:, :, 7]).all()
    assert (table[:, -3, 6] < 0).all() and (table[:, -3, 7] > 0).all()
    assert (1 - (1-table[:, -2, 7])/1.001**7 + .003 < -.10).all()
    assert np.max(abs(table[-1, :, 7]-table[-2, :, 7])) < 1e-5
    grid = source_grid(16)
    assert np.allclose(solve(grid, 0), (0, 1, 0, 0, 1, 1), atol=1e-10)
    for row in table[0, [0, -3, -2]]:
        actual = solve(grid, row[1])
        assert actual[2] <= 2e-12
        assert np.allclose(actual, row[2:], atol=1e-10, rtol=1e-7)
    data = np.loadtxt(ARCHIVE.with_name("directional.txt"), skiprows=1)
    assert data.shape == (5, 9) and np.isfinite(data).all()
    assert np.allclose(data[:, :3], table[:, -3, [0, 1, 7]], atol=1e-9, rtol=0)
    upper, mu, refined, total = data[:, 2:6].T
    assert ((0 < mu) & (mu < 1)).all()
    even = sum((1 + sign*np.sqrt(mu))**(-1.5) for sign in (-1, 1)) / 2
    assert np.allclose(refined, 1-(1-upper)*even, atol=1e-9, rtol=0)
    assert np.allclose(total, 1-(1-refined)/1.001**7+.003, atol=1e-9, rtol=0)
    assert (data[:, 6:] <= refined[:, None]).all() and (total < -.04).all()
    assert np.allclose(bounds(16, 10000), data[0, 2:], atol=1e-9, rtol=0)
    print("Checked five second-moment bounds and replayed the coarsest grid.")
    print("Checked 55 isolated-pump constraint solves and replayed flat space and three pumps.")


if __name__ == "__main__":
    main()
