"""Nonperiodic quadrature for the four-arm normal-mask relay.

NumPy is an optional dependency of this experiment. The numerical truncation
is separate from the continuous invariant in docs/Relay.md.
"""
from dataclasses import dataclass
from math import gamma, pi, sqrt

import numpy as np

from .arms import broadcast, compile_step


@dataclass(frozen=True)
class Design:
    """A resolved fixture for the principal mask, outside the proof hierarchy."""
    degree: int = 16
    aperture: int = 4
    count: int = 8
    spacing: int = 128
    power: int = 1048576

    def __post_init__(self):
        if any(type(x) is not int or x < 1 for x in vars(self).values()):
            raise ValueError("positive integer parameters required")
        if self.degree % 2 or self.degree < 4:
            raise ValueError("use an even transverse degree at least four")
        if self.aperture > 16 or self.degree > 64:
            raise ValueError("outside the numerical fixture range")


def normal_mask(w, design=Design(), order=160):
    """Normalized oscillatory integral, with the radial contour rotated."""
    p = design.degree // 2
    t, weights = np.polynomial.legendre.leggauss(order)
    end = 48**(1/p)
    t = (t+1)*(end/2)
    weights *= (end/2)*np.exp(-t**p)/gamma(1+1/p)
    arg = 1j*np.exp(1j*pi/design.degree)
    return np.exp(arg*np.asarray(w)[..., None]**(2*design.aperture)*t) @ weights


class Kernel:
    """Trapezoidal Fourier integral of the normalized train, divided by K(0)."""
    def __init__(self, design=Design(), *, bins=1024, order=160, cutoff=2.0):
        if bins < 32 or order < 16 or cutoff <= 0:
            raise ValueError("invalid kernel quadrature")
        self.design = design
        self.w = np.linspace(0, cutoff, bins+1)
        coeff = normal_mask(self.w, design, order)**design.count
        coeff[[0, -1]] *= 0.5
        self.origin = coeff.sum()*cutoff/(bins*pi)
        self.coeff = coeff/coeff.sum()

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        flat = x.ravel()
        if not np.all(np.isfinite(x)) or np.any(np.abs(flat)*self.w[1] >= pi):
            raise ValueError("increase Fourier bins for this observation interval")
        out = np.empty(flat.shape, complex)
        for j in range(0, len(flat), 512):
            out[j:j+512] = np.cos(flat[j:j+512,None]*self.w) @ self.coeff
        return out.reshape(x.shape)


class Relay:
    """Field arrays use the last axis for cell-major quadrature samples.

    Input and output carry whole spectra, with no interstage bit decisions.
    Exterior zero cells are included by supplying explicit guard sites.
    """
    def __init__(self, sites, kernel=None, *, half=16, span=8.):
        if type(sites) is not int or sites < 1 or half < 2 or span <= 0:
            raise ValueError("invalid grid")
        self.kernel = kernel or Kernel()
        d = self.kernel.design
        self.sites = sites
        self.center = (np.arange(sites)-(sites-1)/2)*d.spacing
        # Scale to the natural width of cos^(2p). No wraparound.
        dt = min(span, pi*sqrt(d.power)/2)/half
        step = d.spacing*dt/(pi*sqrt(d.power))
        self.half, self.size = half, 2*half+1
        ids = np.arange(-half, half+1)
        offsets = ids*step
        self.x = (self.center[:, None]+offsets).ravel()
        with np.errstate(divide="ignore"):
            c = np.exp(d.power*np.log1p(-np.sin(pi*offsets/d.spacing)**2))
        c[[0,-1]] *= 0.5
        self.weights = c/c.sum()
        # Sample a difference table so neighboring cells share no FFT boundary.
        dc = np.arange(1-sites, sites)
        di = np.arange(-2*half, 2*half+1)
        diff = self.kernel(dc[:, None]*d.spacing + di*step)
        ci = np.repeat(np.arange(sites),self.size)
        oi = np.tile(ids,sites)
        self.matrix = diff[ci[:,None]-ci+sites-1, oi[:,None]-oi+2*half]
        self.peaks = self.matrix[:,half::self.size].copy()
        self.matrix *= np.tile(self.weights,sites)

    def field(self, levels):
        """Prepare a signal or an independent scoring template."""
        levels = np.asarray(levels)
        if levels.ndim == 0 or levels.shape[-1] != self.sites:
            raise ValueError("expected one level per site")
        return levels @ self.peaks.T

    def spectra(self, x, y, reference):
        """Evaluate the seven scalar emissions before the final masks."""
        if any(len(v)!=4 or any(np.shape(u)[-1:] != self.x.shape for u in v)
               for v in (x,y,reference)):
            raise ValueError("three quartets on the configured grid required")
        return compile_step(x,y,reference).output

    def propagate(self, emissions):
        out = np.asarray(emissions) @ self.matrix.T
        if not np.all(np.isfinite(out)):
            raise ArithmeticError("nonfinite relay output")
        return out

    def fork(self, x, y, reference, *, gains=(1,1)):
        """Return two quartets. Each gain may be scalar or a sampled transfer."""
        if len(gains) != 2:
            raise ValueError("two branch gains required")
        field = self.propagate(self.spectra(x,y,reference))
        return tuple(broadcast(field*g) for g in gains)

    def observe(self, emissions, x):
        """Evaluate emitted fields independently between the quadrature sites."""
        x = np.atleast_1d(x)
        samples = self.kernel(x[:,None]-self.x)
        return (np.asarray(emissions)*np.tile(self.weights,self.sites)) @ samples.T
