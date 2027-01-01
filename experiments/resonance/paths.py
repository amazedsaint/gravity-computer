"""Local periodic controls. Whole-plane bounds include the mirrored probe."""
from math import pi
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.forward import (STEP, WAVELENGTH, bands, control_energy,
                                      fourier_mesh, phase_error, ports, propagate)
from gravity_computer.energy import C, G


def combine(x, y, z):
    common, diff = (y+z)/np.sqrt(2), (y-z)/np.sqrt(2)
    a, b = (x+np.sqrt(2)*common)/np.sqrt(3), (np.sqrt(2)*x-common)/np.sqrt(3)
    return np.stack([a, (b-1j*diff)/np.sqrt(2), (b+1j*diff)/np.sqrt(2)])


def read(n, grid, steps, half, sign=1):
    spots, errs = [], []
    for j in range(3):
        seed, q2, distance = fourier_mesh(grid, half, .0005, sign*2**j)
        phase = STEP*n*np.log2(distance)
        field = propagate(seed, q2, phase, .0002, 2*pi/WAVELENGTH, steps)
        spots.append(field)
        errs.append(np.linalg.norm(field-np.exp(1j*STEP*n*j)*seed))
    outputs = combine(*spots)/np.sqrt(3)
    np.testing.assert_allclose(outputs, np.fft.fft(spots, axis=0)/3, atol=1e-13)
    power = np.sum(abs(outputs)**2, axis=(1, 2))
    np.testing.assert_allclose(power.sum(), 1, atol=1e-12)
    return power, max(errs)


def main():
    def inner(x):
        return quad(lambda y: (2-abs(y))**2/((12+x)**2+y*y),
                    -2, 2, points=[0])[0]*(2-abs(x))**2
    total = pi/4*quad(inner, -2, 2, points=[0])[0]
    print(f"Scaled vacuum box limit, absolute pairing {total:.9f}")
    energy = control_energy()
    print(f"1064 nm control {energy:.7e} J, {energy/C**2:.6e} kg equivalent, "
          f"2GE/c^4={2*G*energy/C**4:.5e} m")
    print("Norm budget terms", *[f"{x:.7f}" for x in phase_error()])
    print("False upper, true lower and upper at .006 error", *[f"{x:.6f}" for x in bands(.006)])
    print("Count, grid, steps, half-box mm, NAND fraction, ideal, worst spot norm error")
    for n in (0., .1, .95, 1., 1.1, 1.9, 2., 2.1):
        ideal = ports(n, 0)[:2].sum()
        runs = []
        for grid, steps, half in [(64, 2, .002), (128, 4, .002), (192, 8, .003)]:
            power, err = read(n, grid, steps, half)
            print(f"{n:4.2f} {grid} {steps} {half*1e3:g} {sum(power[:2]):.10f} {ideal:.10f} {err:.7g}")
            if err > .0045 or abs(power[:2].sum()-ideal) > 1e-4:
                raise ArithmeticError("unexpected spatial error")
            runs.append(power)
        reflected, _ = read(n, 128, 4, .002, -1)
        np.testing.assert_allclose(reflected, runs[1], atol=1e-12, rtol=0)
        np.testing.assert_allclose(runs[0], runs[-1], atol=1e-7, rtol=0)


if __name__ == '__main__':
    main()
