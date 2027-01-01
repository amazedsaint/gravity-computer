"""Three-path phase readout on a prescribed parallel null-dust pulse.

The spatial combiner and path preparation are external. A dimensionless
output fraction is not an autonomous gravitational input.
"""
from math import isfinite, log, pi, sqrt
import numpy as np
from .energy import C, G

STEP = 2*pi/3
WAVELENGTH = 1.064e-6


def control_energy(wavelength=WAVELENGTH, radius_ratio=4.):
    """Joules to span 4π/3 in the exterior logarithmic potential."""
    if not (isfinite(wavelength) and wavelength > 0 and
            isfinite(radius_ratio) and radius_ratio > 1):
        raise ValueError("positive wavelength and ordered impact parameters required")
    return C**4*wavelength/(12*G*log(radius_ratio))


def ports(a, b, *, step=STEP):
    """Power fractions on the three count ports for scalar or array inputs."""
    phase = np.asarray(step)*(np.asarray(a)+np.asarray(b))
    z = np.exp(1j*phase[..., None]*np.arange(3))
    return abs(np.fft.fft(z, axis=-1)/3)**2


def phase_error(*, radius=1., width=.0005, length=.0002,
                fractional_band=1e-4, total=2.1, wavelength=WAVELENGTH):
    """L² error against ideal count phases on six disjoint compact spots.

    SI distances. length is the entire u interval from entry to exit.
    The exterior field must hold on all spots, nearest center at radius.
    """
    if not (0 < width < radius/2 and length > 0 and 0 <= fractional_band < 1
            and wavelength > 0 and total >= 0 and all(map(isfinite, (
                radius, width, length, fractional_band, total, wavelength)))):
        raise ValueError("invalid spot, pulse or bandwidth")
    k = 2*pi/wavelength
    slope = STEP*total*(1+fractional_band)/log(2)/(radius-width)
    spatial = width*slope
    chromatic = fractional_band*2*STEP*total
    lap = sqrt(134.4)/width**2 + 2*slope*sqrt(8.4)/width + slope**2
    diffraction = length*lap/(4*k*(1-fractional_band))
    return spatial, chromatic, diffraction


def bands(error, tolerance=.05):
    """Two-copy bounds on the sum of count-port 0 and 1 powers per probe."""
    if not (0 <= error and isfinite(error) and 0 <= tolerance < .25):
        raise ValueError("invalid norm error or input tolerance")
    spread = 2*tolerance*STEP*sqrt(2/3)
    leakage = min(1., spread)
    e = sqrt(2)*error
    return (leakage+e)**2, max(0., sqrt(1-leakage**2)-e)**2, (1+e)**2


def fourier_mesh(size, half_box, radius, center):
    """Periodic transverse grid for diffraction controls, in SI units."""
    x = np.arange(size)*2*half_box/size-half_box
    k = pi*np.fft.fftfreq(size)*size/half_box
    y = x[:, None]
    probe = np.maximum(1-(x*x+y*y)/radius**2, 0.)**3
    return probe/np.linalg.norm(probe), k*k+k[:, None]**2, np.hypot(center+x, y)


def propagate(probe, q2, phase, length, k, steps):
    """Strang splitting of i∂u ψ = (kH+Δ/(4k))ψ in a uniform u slab.

    phase is the signed total eikonal phase −k∫H du.
    """
    if steps < 1 or k <= 0 or length <= 0:
        raise ValueError("positive integration parameters required")
    v = np.exp(.5j*phase/steps)
    d = np.exp(.25j*length*q2/(steps*k))
    y = probe
    for _ in range(steps):
        y = v*np.fft.ifft2(d*np.fft.fft2(v*y))
    return y
