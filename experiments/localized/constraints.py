"""Localized vacuum Cauchy data. No evolution or detector is prescribed here."""
from itertools import product
from math import factorial
from functools import lru_cache
import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.special import beta


def tt(x, y, z, e):
    """Compact TT field centred at the origin. Last two dimensions are i,j."""
    e = np.asarray(e, dtype=float)
    e = e / np.linalg.norm(e)
    r = np.stack(np.broadcast_arrays(x, y, z), axis=-1)
    s = np.sum(r*r, axis=-1, keepdims=True)
    L = np.maximum(0., 1.-s)
    v = np.cross(e, r)
    d = 2*L**8*e - 8*L**7*(s*e - (r@e)[..., None]*r)
    u = v[..., :, None]*d[..., None, :]
    return u + np.swapaxes(u, -1, -2)


def packets(x, y, z, tilt=False):
    """Disjoint unit balls with aligned axes or an oblique right-hand axis."""
    return tt(x+1.5, y, z, (0,0,1)), tt(x-1.5, y, z, (1,2,3) if tilt else (0,1,0))


@lru_cache(maxsize=1)
def self_weight(sigma=5):
    """Choose the diagonal to integrate a smooth radial test source at the origin."""
    a = 7*sigma
    x,y,z = np.ogrid[-a:a+1,-a:a+1,-a:a+1]
    r2 = x*x+y*y+z*z
    r2 = r2[r2>0]
    u = r2 / sigma**2
    probe = np.exp(-u)*sum(u**j/factorial(j) for j in range(5))
    return 10*np.pi*sigma**2 - np.sum(probe / np.sqrt(r2))


def newton(shape, h):
    """Free-space convolution on the source box. The zero padding avoids aliasing."""
    big = tuple(2*n for n in shape)
    index = np.ogrid[tuple(slice(0, n) for n in big)]
    r2 = sum(np.minimum(i, n-i)**2 for i, n in zip(index, big))
    r2[0,0,0] = 1
    kernel = 1./np.sqrt(r2)
    kernel[0,0,0] = self_weight()
    multiplier = rfftn(kernel) * (h*h/(32*np.pi))
    window = tuple(slice(n) for n in shape)

    def apply(source):
        return irfftn(multiplier*rfftn(source, s=big), s=big)[window]
    return apply


def solve(power, h):
    green = newton(power.shape, h)
    psi = np.ones_like(power)
    for j in range(32):
        correction = green(power * psi**(-7))
        res = np.max(abs(psi-1-correction))
        if res < 2.e-14:
            break
        psi = 1 + correction
    else:
        raise ArithmeticError("fixed point failed to converge")
    assert psi.min() >= 1
    source = power * psi**(-7)
    mass = h**3 * np.sum(source)/(16*np.pi)
    # Independent local second difference in the interior, not the integral residual.
    lap = sum((-np.roll(psi,2,j) + 16*np.roll(psi,1,j) - 30*psi
               + 16*np.roll(psi,-1,j) - np.roll(psi,-2,j))
              for j in range(3))/(12*h**2)
    defect = (8*lap + source)[2:-2,2:-2,2:-2]
    return mass, psi.max()-1, res, np.max(abs(defect)) / np.max(source)


def peak(a):
    return np.max(abs(a))


def trial(n, tilt):
    h = 1/n
    axes = [(np.arange(side*n)+.5)*h - side/2 for side in (5,2,2)]
    x,y,z = np.ix_(*axes)
    a,b = packets(x,y,z,tilt)
    T = a + b
    power = np.sum(T*T,axis=(-1,-2))
    assert peak(np.trace(T,axis1=-1,axis2=-2)) < 1.e-14
    assert peak(T-np.swapaxes(T,-1,-2)) == 0.
    assert peak(a*b) == 0.
    # All bit pairs share exactly the same density and therefore one solve.
    for s,t in product((1,-1),repeat=2):
        assert np.array_equal(np.sum((s*a+t*b)**2,axis=(-1,-2)),power)
    div = np.zeros(T.shape[:-1])
    for j in range(3):
        f = T[...,j,:]
        div += (np.roll(f,2,j) - 8*np.roll(f,1,j)
                + 8*np.roll(f,-1,j)-np.roll(f,-2,j))/(12*h)
    dimless_div = peak(div[2:-2,2:-2,2:-2])/peak(T)
    signs = np.array([1.,-1.,1.])
    reflected = T[:,::-1,:,:,:]*np.outer(signs,signs)
    defect = np.sqrt(np.sum((reflected+T)**2)/np.sum(power))
    assert (defect > .1) if tilt else (defect < 1.e-12)
    mass0 = h**3*np.sum(power)/(16*np.pi)
    mass, shift, residual, pde = solve(power,h)
    # Closed integral at psi=1 from radial beta moments of a single ball, twice.
    leading = (16/3*beta(2.5,17)-512/15*beta(3.5,16)+1024/15*beta(4.5,15))/4
    assert leading*(1+1/16)**(-7) < mass < leading
    return (mass, shift, abs(mass0/leading-1), residual, pde, dimless_div, defect)


def main():
    assert abs(self_weight()-self_weight(6)) < 1.e-8
    print("Two compact TT seeds. Four bit rows per geometry, identical densities.")
    print("tilt cells/radius ADM max_psi_minus_1 rel_M0_err fixed_pt local_PDE div mirror_defect")
    records = []
    for tilt in (False,True):
        rows = []
        for n in (8,12,16,24):
            r = trial(n,tilt)
            rows.append(r)
            print(int(tilt), n, *(f"{v:.9g}" for v in r))
        assert rows[-1][2] < 1.e-8
        assert rows[-1][4] < min(.001, .25*rows[0][4])
        assert rows[-1][5] < .05*rows[0][5]
        assert abs(rows[-1][0]/rows[-2][0]-1) < 2.e-5
        records.append(rows[-1][0])
    print("ADM masses after exact all-coordinate dilation (derived, no evolved cascade)")
    for k in (1,4,16,64):
        print(k, *(f"{v/k:.10g}" for v in records))


if __name__ == "__main__":
    main()
