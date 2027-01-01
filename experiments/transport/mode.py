"""Separated transverse scalar factors in the alternating vacuum pulse train.

The negative v-frequency convention gives i psi_u = -(psi_YY+h Y² psi)/2.
No pump, nonlinearity, mask, projection or fit between cells.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.reversal import transverse, slab


def gaussian(w, gap, axis=1):
    # Integrate q''=h q, amplitude'/amplitude=-q'/(2q).
    # Follow the phase continuously rather than choosing a square-root sign.
    z = np.array([1., w, 1.], complex)
    for length, sign in ((gap, 0), (1, 1), (1, -1), (.05, 0)):
        def ode(u, z):
            q, p, amp = z
            h = axis*sign*56*(u*(1-u))**3
            return p, h*q, -p*amp/(2*q)
        sol = solve_ivp(ode, (0, length), z, rtol=1e-12, atol=1e-14, method="DOP853")
        assert sol.success
        z = sol.y[:, -1]
    return z[1]/z[0], z[2]


def split(w, amp, gap, n, width, steps, cycles=8, axis=1):
    y = (np.arange(n)-n//2)*width/n
    k = 2*np.pi*np.fft.fftfreq(n, d=width/n)
    initial = np.exp(.5j*w*y*y)
    initial /= np.linalg.norm(initial)
    state = initial.copy()
    def drift(z, length):
        return np.fft.ifft(np.exp(-.5j*k*k*length)*np.fft.fft(z))

    error = norm = edge = 0.
    outside = abs(y) > .45*width
    dt = 1/steps
    kick = [np.exp(.5j*dt*axis*56*(t*(1-t))**3*y*y)
            for t in (np.arange(steps)+.5)*dt]
    for cell in range(1, cycles+1):
        state = drift(state, gap+dt/2)
        for factor in kick + [x.conj() for x in kick]:
            state = drift(state*factor, dt)
            edge = max(edge, np.linalg.norm(state[outside]))
        state = drift(state, .05-dt/2)
        error = max(error, np.linalg.norm(state-amp**cell*initial))
        norm = max(norm, abs(np.linalg.norm(state)-1))
    return error, norm, edge


def main():
    link, matrix = transverse()
    gap = link.period-2.05
    (a, b), (_, d) = matrix
    w = (d-a+1j*np.sqrt(4-(a+d)**2))/(2*b)
    out, amp = gaussian(w, gap)
    print("Complex Gaussian, one y factor only. Eight cells without resetting the field.")
    print("w %.10f %+.10fi  phase/cell %.10f rad" % (w.real, w.imag, np.angle(amp)))
    assert abs(out-w) < 1e-10 and abs(abs(amp)-1) < 1e-10
    print("grid span steps/slab  max complex error  norm drift  outer 10% norm at pulse steps")
    for n, width, steps in [(512, 80, 32), (512, 80, 64), (512, 80, 128),
                            (1024, 120, 128), (1024, 120, 256)]:
        err, norm, edge = split(w, amp, gap, n, width, steps)
        print(n, width, steps, "%.6e %.3e %.3e" % (err, norm, edge))
        assert norm < 1e-9
    assert err < 1e-4 and edge < 1e-7
    control = split(1j*w.imag, amp, gap, 1024, 120, 128, cycles=1)[0]
    print("Removing the initial quadratic phase, first-cell error %.6f" % control)
    assert control > .1

    # Other transverse coordinate, measured relative to its moving ray.
    a, b, c, d = slab(-.4)[:, :, -1]
    minus, plus = np.array([[a, b], [c, d]]).transpose(2, 0, 1)
    mx = np.array([[1., .05], [0., 1.]]) @ plus @ minus @ np.array([[1., gap], [0., 1.]])
    (a, b), (c, d) = mx
    wx = (d-a+1j*np.sqrt(4-(a+d)**2))/(2*b)
    out, ax = gaussian(wx, gap, axis=-1)
    assert abs(out-wx) < 1e-10 and abs(abs(ax)-1) < 1e-10
    print("Moving x factor. w %.10f %+.10fi phase/cell %.10f rad" %
          (wx.real, wx.imag, np.angle(ax)))
    for steps in (64, 128, 256):
        err, norm, edge = split(wx, ax, gap, 1024, 120, steps, axis=-1)
        print(steps, "%.6e %.3e %.3e" % (err, norm, edge))
    assert err < 1e-4 and edge < 1e-7

    # Hypothetical uniform coupling on a centered flat interval. The
    # transverse spectrum of the Gaussian is normal in intensity.
    kappa = 2*np.pi*1024*link.momentum/np.sqrt(2)
    rate = abs(link.incident-link.outgoing)*np.sqrt(kappa)*abs(wx)/np.sqrt(2*wx.imag)
    print("Fixed pumps, normalized sinc response only. RMS mismatch %.8f" % rate)
    print("duration, matched amplitude, mean squared response, shape error vs 1")
    nodes, weights = np.polynomial.hermite.hermgauss(80)
    weights /= np.sqrt(np.pi)
    for length in (.005, .02, .05, .1):
        z = rate*length
        response = np.sinc(nodes*np.sqrt(2)*z/(2*np.pi))
        mean, power = weights@response, weights@(response**2)
        # Independent time-domain quadrature using a Gaussian characteristic function.
        check = quad(lambda t: np.exp(-.5*(t*z)**2), -.5, .5)[0]
        check2 = quad(lambda t: 2*(1-t)*np.exp(-.5*(t*z)**2), 0, 1)[0]
        assert abs(mean-check) < 1e-11 and abs(power-check2) < 1e-11
        print("%.3f %.8f %.8f %.8f" % (length, mean, power,
              np.sqrt(weights@((response-1)**2))))


if __name__ == "__main__":
    main()
