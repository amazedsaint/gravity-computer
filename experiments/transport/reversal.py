"""Independent RK4 ray propagation, finite differences and clock controls."""
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.reversal import clock, route, train, transverse


def integrate(y, sign, n):
    def ode(t, y):
        x, z, p, r, v = y
        h = sign*22.4*t**3*(1-t)**3
        return np.array([p, r, h*x, -h*z, (p*p+r*r+h*(x*x-z*z))/2])

    dt = 1/n
    for i in range(n):
        t = i*dt
        a = ode(t, y)
        b = ode(t+dt/2, y+dt*a/2)
        c = ode(t+dt/2, y+dt*b/2)
        d = ode(t+dt, y+dt*c)
        y += dt*(a+2*b+2*c+d)/6
    return y


def fly(x, y, v, V, stop, n):
    x, y, p, r, v1 = integrate(np.array([x, y, 0., 0., v]), -1, n)
    assert v1 < V
    scale = 2/(p*p+r*r)
    q, w = p*scale, r*scale
    g = V-v1
    start = np.array([x+q*g, y+w*g, q, w, 1+g*scale])
    x, y, s, z, u = integrate(start, 1, n)
    drift = stop-V-1
    freq = .75/scale*(2+s*s+z*z)/2
    return np.array([x+drift*s, y+drift*z, u+drift*(s*s+z*z)/2, s, freq])


def error(n, steps=1024, ppm=0):
    t = np.linspace(-n/1024, n/1024, steps+1)
    phase, gain, x = clock(t, second=.16*(1+ppm*1e-6))

    def packet(z):
        angle = 2*pi*1024*z
        return np.where(abs(angle) <= pi*n,
                        np.cos(angle/(2*n))**4*np.exp(1j*angle), 0.)

    target = route().gain*packet(t)
    return np.linalg.norm(gain*packet(phase)-target)/np.linalg.norm(target), np.ptp(x)


def main():
    print("Recurring high slot with conditional K emission")
    for sign in (-1, 1):
        link = train(sign)
        for key, val in vars(link).items():
            print(key, "%.11f" % val)
        # Evolve 16 edges with no transverse reset. Each new K takes
        # the direction and frequency of the common gate output.
        x, v = link.gate_x, 0.
        worst = 0.
        for j in range(16):
            p = link.incident
            dt = link.period-1.05
            x, _, s, _, v = integrate(
                np.array([x+dt*p, 0., p, 0., v+dt*p*p/2]), -1, 512)
            x += .05*s
            v += .025*s*s
            worst = max(worst, abs(x-link.gate_x), abs(v-(j+1)*link.delta_v),
                        abs(link.momentum*(2+s*s)/4-1), abs(s-link.outgoing))
        print("16 edges, max absolute discrepancy %.4e" % worst)
        assert worst < 1e-6
    for alternating in (False, True):
        link, matrix = transverse(alternating)
        print("Alternating", alternating, "period, gain, y trace, spectral radius, y scales after 1,2")
        print("%.10f %.10f %.10f %.10f %.10f %.10f" % (
            link.period, link.gain, matrix.trace(), max(abs(np.linalg.eigvals(matrix))),
            matrix[0, 0], (matrix@matrix)[0, 0]))
        assert abs(np.linalg.det(matrix)-1) < 1e-10
        if alternating:
            (a, b), (c, d) = matrix
            w = (d-a+1j*sqrt(4-matrix.trace()**2))/(2*b)
            print("Matched y curvature", "%.10f %+.10fi" % (w.real, w.imag))
            assert w.imag > 0 and abs((c+d*w)/(a+b*w)-w) < 1e-10
            assert abs(abs(a+b*w)-1) < 1e-10
            # Direct integration of one displaced ray through both signs.
            ray = np.array([link.launch_x, .001, link.incident, 0., 0.])
            for sign in (-2.5, 2.5):
                ray = integrate(ray, sign, 512)
            assert abs(ray[0]+.05*ray[2]-link.gate_x) < 1e-8
            assert abs(ray[2]-link.outgoing) < 1e-8
            assert abs(ray[1]+.05*ray[3]-.001*a) < 1e-10
    ref = route()
    print("Nominal route, mirror all x and slopes for the other sign")
    for key, val in vars(ref).items():
        print(key, "%.11f" % val)
    print("RK4 steps, max error in position/time/slope/frequency, absolute gain error")
    for n in (16, 32, 64, 128, 256):
        def endpoint(x, y):
            return fly(x, y, 0., ref.entry_v, ref.receiver_v, n)
        x = ref.launch_x
        h = 1e-5
        jac = np.stack([endpoint(x+h, 0)-endpoint(x-h, 0),
                        endpoint(x, h)-endpoint(x, -h)])[:, :2]/(2*h)
        gain = abs(np.linalg.det(jac))**(-.5)
        err = max(abs(endpoint(s*x, 0) - [s*ref.receiver_x, 0, ref.receiver_u,
                                          s*sqrt(2), 1]).max() for s in (-1, 1))
        print(n, "%.4e %.4e" % (err, abs(gain-ref.gain)))
    assert err < 1e-8 and abs(gain-ref.gain) < 1e-7
    # Forward traces independent of the inverse clock formula.
    t = np.linspace(-.03, .03, 7)
    z, _, launches = clock(t)
    worst = 0
    for dt, phase, x in zip(t/sqrt(2), z, launches):
        out = fly(x, 0, phase*sqrt(2)/1.5, ref.entry_v, ref.receiver_v+dt, 256)
        worst = max(worst, abs(out[0]-ref.receiver_x), abs(out[2]-ref.receiver_u-dt))
    print("Clock inverse replay, worst x or u residual %.4e" % worst)
    assert worst < 1e-8
    print("Cycles, second pulse ppm, relative complex strain error, launch span")
    for n in (8, 16, 32, 64):
        for ppm in (0, 1, 10, -10):
            e, span = error(n, 2048, ppm)
            assert abs(e-error(n, 1024, ppm)[0]) < 1e-8
            print(n, ppm, "%.8f %.8f" % (e, span))
    print("Off-center launch scale, final frequency and cosine along -z")
    for lam in (.95, 1., 1.05):
        y = fly(lam*ref.launch_x, 0., 0., ref.entry_v, ref.receiver_v, 256)
        assert abs(y[4]-(1+lam**2)/2) < 1e-8
        print(lam, "%.6f %.6f" % (y[4], (y[3]**2-2)/(y[3]**2+2)))


if __name__ == "__main__":
    main()
