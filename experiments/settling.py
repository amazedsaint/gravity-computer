"""Method of steps for the two multiplier circuit with one return delay."""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer.settling import margins, response, target


def evolve(f, ratio=.1, delay=.05, steps=100, duration=5, previous=None):
    """Classical RK4 with cubic Hermite output for the delayed tap."""
    f = np.atleast_1d(f)
    n, lag = duration*steps, round(delay*steps)
    if delay < 0 or abs(delay*steps-lag) > 1e-10:
        raise ValueError("delay must be a nonnegative whole number of steps")
    dt = 1/steps
    c = np.zeros_like(f, dtype=float)
    y = np.zeros((n+1, f.size))
    dy = np.zeros_like(y)
    if previous is not None:
        c[:] = 2/(1+previous**2)
        y[0] = target(previous)

    def rhs(a, b, tap):
        return (2-a-f*(tap if lag else b))/ratio, f*a-b

    for i in range(n):
        j = i-lag
        first, last = y[max(j, 0)], y[max(j+1, 0)]
        middle = y[0] if j < 0 else (first+last)/2+dt*(dy[j]-dy[j+1])/8
        u, v = rhs(c, y[i], first)
        a, b = rhs(c+dt*u/2, y[i]+dt*v/2, middle)
        p, q = rhs(c+dt*a/2, y[i]+dt*b/2, middle)
        s, t = rhs(c+dt*p, y[i]+dt*q, last)
        c += dt*(u+2*a+2*p+s)/6
        y[i+1] = y[i]+dt*(v+2*b+2*q+t)/6
        dy[i+1] = f*c-y[i+1]
    return y


def transform_step(f):
    """Invert the delayed transfer function on Re(s)=1 by a Fourier sum.
    Period 32 in slow time. Sample every sixteenth point for the RK grid.
    """
    count = 32*240*16
    s = 1+2j*np.pi*np.fft.fftfreq(count, d=32/count)
    spectrum = 2*f/(s*((1+.1*s)*(1+s)+f*f*np.exp(-.05*s)))
    samples = np.fft.ifft(spectrum).real[:5*240*16+1:16]
    return count/32*samples*np.exp(np.arange(samples.size)/240)


def main():
    print("Ideal RC model, upper drive 1.1, ratio .1, delay .05, time 5")
    print("monotone and contraction margins %.9f %.9f" % margins())
    pos = np.linspace(.9, 1.1, 201)
    f = np.r_[-pos, pos]
    exact = np.array([response(x, 5) for x in f])
    old = None
    for steps in (60, 120, 240):
        y = evolve(f, steps=steps)
        error = abs(y[-1]-np.sign(f)).max()
        inc = (np.diff(y, axis=0)*np.sign(f)).min()
        free = abs(evolve(f, delay=0, steps=steps)[-1]-exact).max()
        diff = "n/a" if old is None else "%.3e" % abs(old-y[::2]).max()
        print(f"{steps} steps/RC, max rail error {error:.9f}, min directed increment "
              f"{inc:.3e}, zero delay analytic error {free:.3e}, mesh difference {diff}")
        if error >= .0056 or inc < 0 or free > 1e-8:
            raise ArithmeticError("step check")
        old = y
    discrepancy = max(abs(transform_step(f[i])-old[:, i]).max()
                      for i in [0, 100, 200, 201, 301, 401])
    print(f"Six delayed steps vs inverse Laplace sum, maximum difference {discrepancy:.3e}")
    if discrepancy > 1e-7:
        raise ArithmeticError("transform check")
    equal = evolve(1., ratio=1., delay=0., steps=240).max()
    stale = evolve(1.1, delay=0., steps=240, previous=1.).max()
    print(f"Equal RC peak {equal:.8f}, stale state 1 -> 1.1 peak {stale:.8f}, "
          f"stale final target {target(1.1):.8f}")
    if not (equal > 1.04 and stale > 1 and target(1.1) < 1):
        raise ArithmeticError("missing rejection control")


if __name__ == '__main__':
    main()
