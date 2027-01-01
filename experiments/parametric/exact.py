"""Independent checks of the three-stage nominal construction in ExactSwitch.md.

SciPy integrates the complex ODE and its full real first variation. No SDK
or interval-certificate code is called. Spatial effects and loss are absent.
"""
from itertools import product
from math import acosh, asinh, hypot, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def balance(lam):
    return 1 - lam**2 - 2*lam*asinh(lam)/hypot(1, lam)


a = 1/sqrt(3)
A = sqrt(2)/3
lam = brentq(balance, 0, 1, xtol=1e-15)
EQUALIZE = (0., acosh(sqrt(1.5))/a)
CANCEL = (lam*A, 2*asinh(lam)/(A*hypot(1, lam)))
BOOST = (4/3, acosh(3)/sqrt(2))
RECIPE = (EQUALIZE, CANCEL, BOOST)
MIX = np.array([[-a, -a, -a], [1/sqrt(2), -1/sqrt(2), 0.],
                [1/sqrt(6), 1/sqrt(6), -2/sqrt(6)]])
SPLIT = np.array([[1., 1.], [1., -1.]])/sqrt(2)
AREA = np.kron(np.diag([1., .5]), np.array([[0.,1.],[-1.,0.]]))


def rhs(t, state):
    # Column zero is the solution. The others perturb Re s, Im s, Re b, Im b.
    f = state.reshape(2, 5)
    s, b = f[:, 0]
    ds, db = f[:, 1:]
    out = np.empty_like(f)
    out[:, 0] = np.conj(s)*b, -s*s
    out[0, 1:] = np.conj(ds)*b + np.conj(s)*db
    out[1, 1:] = -2*s*ds
    return out.ravel()


def integrate(signal, pump, time):
    start = np.array([[signal, 1., 1j, 0., 0.],
                      [pump, 0., 0., 1., 1j]], dtype=complex)
    sol = solve_ivp(rhs, (0., time), start.ravel(), method="DOP853",
                    atol=1e-15, rtol=4e-14)
    assert sol.success
    end = sol.y[:, -1].reshape(2, 5)
    jac = np.stack([end[:, 1:].real, end[:, 1:].imag], axis=1).reshape(4,4)
    s, b = end[:, 0]
    assert abs(abs(s)**2 + abs(b)**2 - abs(signal)**2 - abs(pump)**2) < 1e-11
    assert abs((s*s*np.conj(b) - signal*signal*np.conj(pump)).imag) < 1e-11
    assert np.max(abs(jac.T @ AREA @ jac - AREA)) < 1e-10
    return s, b, jac


def cascade(seed, recipe=RECIPE):
    total = np.eye(2)
    records = []
    s = seed
    for pump, time in recipe:
        s, b, jac = integrate(s, pump, time)
        total = jac[:2, :2] @ total
        records.append((s, b, jac))
    return s/sqrt(2), total/sqrt(2), records


def target(x, y):
    # Logical 0 is +1. The only positive NAND output sign occurs at word 11.
    return 1 if x == -1 and y == -1 else -1


def nominal_checks():
    assert np.max(abs(MIX.T @ MIX - np.eye(3))) < 1e-15
    signs = (1., -1.)
    errors = []
    fork_errors = []
    for x, y in product(signs, repeat=2):
        s0, h1, h2 = MIX @ [x, y, 1.]
        sig = target(x, y)
        child, J, records = cascade(s0)
        (s1, b1, _), (s2, b2, J2), (s3, b3, _) = records
        residual = np.diag([-sig/lam, -2*sig*lam])
        assert max(abs(s1-sig*A), abs(s2-sig*A), abs(b2+lam*A), abs(b3)) < 1e-11
        assert np.max(abs(J2[:2, :2])) < 1e-11
        assert np.max(abs(J2[2:, :2]-residual)) < 1e-11
        assert abs(np.linalg.det(J2[2:, :2])-2) < 1e-11
        assert np.max(abs(J)) < 1e-11
        left, right = SPLIT @ [s3, 0.]
        errors.append(max(abs(child-sig), abs(left-sig), abs(right-sig)))
        power = sum(abs(x)**2 for x in (h1,h2,b1,b2,b3,left,right))
        assert abs(power - 3 - sum(p*p for p,_ in RECIPE)) < 1e-11

        # Invert every stage with its own terminal pump, including its phase.
        reverse, blank = SPLIT.T @ [left, right]
        assert abs(blank) < 1e-12
        for (_, b, _), (p, time) in zip(reversed(records), reversed(RECIPE)):
            reverse, recovered, _ = integrate(reverse, b, -time)
            assert abs(recovered-p) < 1e-11
        assert max(abs(MIX.T @ [reverse,h1,h2] - [x,y,1.])) < 1e-11
        for u,v in product(signs, repeat=2):
            # Feed both actual port amplitudes directly, with fresh supplies.
            f = cascade(-a*(left+u+1))[0]
            g = cascade(-a*(right+v+1))[0]
            fork_errors.append(max(abs(f-target(sig,u)), abs(g-target(sig,v))))
    assert len(fork_errors)==16 and max(errors+fork_errors) < 1e-11
    print("Max parent and fork errors", max(errors), max(fork_errors))
    print("All four inverse maps, signal Jacobians and history determinants passed.")


def complex_checks():
    # At non-real seeds and pumps the two quadratures can couple.
    start = np.array([.52,.04,.31,-.02])
    def run(x):
        s,b,J = integrate(complex(*x[:2]), complex(*x[2:]), CANCEL[1])
        return np.array([s.real,s.imag,b.real,b.imag]), J
    step = 1.e-5
    numerical = np.column_stack([(run(start+d)[0]-run(start-d)[0])/(2*step)
                                 for d in step*np.eye(4)])
    err = np.max(abs(numerical-run(start)[1]))
    assert err < 1e-8
    print("Off-axis finite-difference Jacobian discrepancy", err)


def controls():
    # Each control removes exactly one stage, with the same remaining settings.
    tests = []
    for j in range(3):
        outputs = [cascade(v, RECIPE[:j]+RECIPE[j+1:]) for v in (a,3*a)]
        err = max(abs(s-1) for s,_,_ in outputs)
        sensitivity = max(np.max(abs(J)) for _,J,_ in outputs)
        tests.append((err,sensitivity))
        print("Omit stage",j+1,"nominal magnitude error",err,"max derivative",sensitivity)
    assert tests[0][0] > .01
    assert tests[1][0] < 1e-11 and tests[1][1] > .01
    assert tests[2][0] > .6
    # Erasing the reference kills the two unlike-input seeds.
    for x in (1., -1.):
        assert cascade((MIX @ [x,-x,0])[0])[0] == 0
    print("Reference erasure leaves zero signal on 01 and 10.")


def real_map(v):
    x = np.asarray(v)
    for B, t in RECIPE:
        E = np.hypot(x,B)
        x = E/np.cosh(np.arcsinh(B/x)-t*E)
    return x/sqrt(2)


def real_scan():
    for lo,hi in ((.79,3.21),(.79,1.21),(2.79,3.21)):
        v = np.linspace(lo,hi,200001)*a
        child = real_map(v)
        i = np.argmax(abs(child-1))
        error = abs(child[i]-1)
        assert error < .004
        # Check a maximizer of the sampled error against the independent ODE.
        assert abs(cascade(v[i])[0]-child[i]) < 1.e-11
        print("Real scan scaled limits", lo,hi,"worst sampled error",error,
              "at magnitude",v[i])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print("Root",lam,"pumps and durations",RECIPE)
    nominal_checks()
    complex_checks()
    controls()
    real_scan()
