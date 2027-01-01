"""Independent numerical check by first-kind connections and lower Riemann.

Use only unreduced Ricci and the gauge condition. The mixed metric coefficients
are unknown symmetric matrices. Solve for them by least squares, including
the resonant secular field with no constant TT component. No reduced source
formula or intermediate wave denominator from the exact checker is used.
"""
from functools import lru_cache
from math import sqrt

import numpy as np

ETA = np.diag([-1., 1., 1., 1.])
TIME = np.array([1., 0., 0., 0.])
ZERO = np.zeros((4, 4), complex)
PAIR = np.triu_indices(4)
BASIS = np.zeros((10, 4, 4))
BASIS[np.arange(10), PAIR[0], PAIR[1]] = 1
BASIS[np.arange(10), PAIR[1], PAIR[0]] = 1


def connection(first):
    """first[i,j,k] is the derivative of metric entry j,k along coordinate i."""
    return (first.transpose(1, 0, 2) + first.transpose(1, 2, 0) - first)/2


def second_terms(dd):
    """Coordinate second derivatives in lower Riemann, indices (i,j,k,l)."""
    return (dd.transpose(2, 0, 1, 3) + dd.transpose(0, 2, 3, 1)
            - dd.transpose(2, 0, 3, 1) - dd.transpose(0, 2, 1, 3))/2


def tt(h):
    """Two coefficients in the helicity basis on the xy screen."""
    v = np.array([1, 1j])
    return np.array([w @ h[1:3, 1:3] @ w / 2 for w in (v.conj(), v)])


def linear_rows(k, n, m, resonant):
    """Unreduced Ricci and gauge linearization for (N+T M) exp(i k X)."""
    rows = []
    for t in ((0, 1) if resonant else (0,)):
        h = n+t*m
        d = np.einsum("i,jk->ijk", 1j*k, h) + np.einsum("i,jk->ijk", TIME, m)
        dd = np.einsum("i,j,kl->ijkl", -k, k, h)
        dd += np.einsum("ij,kl->ijkl", 1j*(np.outer(TIME, k) + np.outer(k, TIME)), m)
        ric = np.einsum("ik,ijkl->jl", ETA, second_terms(dd))
        gauge = np.einsum("ij,kij->k", ETA, connection(d))
        rows.extend([ric[PAIR], gauge])
    if resonant:
        rows.append(tt(n))
    return np.concatenate(rows)


@lru_cache(maxsize=96)
def system(frequency, resonant):
    k = np.array(frequency)
    columns = [linear_rows(k, h, ZERO, resonant) for h in BASIS]
    if resonant:
        columns += [linear_rows(k, ZERO, h, True) for h in BASIS]
    return np.column_stack(columns)


def solve(k, ric, gauge, resonant):
    """The null system leaves a four-dimensional constant gauge freedom."""
    rhs = -np.concatenate([ric[PAIR], gauge])
    if resonant:
        rhs = np.concatenate([rhs, rhs, np.zeros(2)])
    op = system(tuple(k), resonant)
    values, _, rank, _ = np.linalg.lstsq(op, rhs, rcond=1e-12)
    assert rank == (16 if resonant else 10)
    assert np.linalg.norm(op @ values - rhs) < 1e-9
    return np.einsum("mn,nij->mij", values.reshape(-1, 10), BASIS)


def crossing(t, ratios, fields):
    """The four input ratios and amplitudes are at positive frequency."""
    a = (1+t*t)/2
    b = (1-t*t)/2
    carriers = np.array([[1, 1, 0, 0], [1, -1, 0, 0],
                         [-a, 0, t, b], [-a, 0, -t, b]])
    screens = np.array([[0, 0, 1, 1j], [0, 0, 1, -1j],
                        [0, 1, -1j*b/a, 1j*t/a], [0, 1, -1j*b/a, -1j*t/a]])
    h = {}
    for i, v in enumerate(screens):
        p = np.outer(v, v)/2
        wave = fields[i]*(p + ratios[i]*p.conj())
        h[1 << i] = wave if i < 2 else wave.conj()
    inv = {0: ETA}
    gamma, curvature = {}, {}
    for s in range(1, 16):
        k = sum(carriers[i] for i in range(4) if s & (1 << i))
        subsets = [a for a in range(1, s+1) if a & s == a]
        h.setdefault(s, ZERO)
        for trial in range(2):
            gamma[s] = connection(np.einsum("i,jk->ijk", 1j*k, h[s]))
            dd = np.einsum("i,j,kl->ijkl", -k, k, h[s])
            curvature[s] = second_terms(dd)
            for left in subsets:
                for right in subsets:
                    if left & right:
                        continue
                    factors = inv[s ^ left ^ right], gamma[left], gamma[right]
                    curvature[s] += (np.einsum("mn,mli,nkj->ijkl", *factors)
                                     - np.einsum("mn,mki,nlj->ijkl", *factors))
            ric = sum(np.einsum("ik,ijkl->jl", inv[s ^ a], curvature[a]) for a in subsets)
            gauge = sum(np.einsum("ij,kij->k", inv[s ^ a], gamma[a]) for a in subsets)
            assert np.linalg.norm(ric-ric.T) < 1e-9
            if s == 15:
                _, slope = solve(k, ric, gauge, True)
                return -2*tt(ric), tt(slope)
            if s.bit_count() == 1 or trial:
                assert np.linalg.norm(ric) + np.linalg.norm(gauge) < 1e-9
                break
            h[s], = solve(k, ric, gauge, False)
        inv[s] = -sum(inv[s ^ a] @ h[a] @ ETA for a in subsets)
    raise ArithmeticError("missing output")


def run():
    if not __debug__:
        raise SystemExit("Run without -O so checks are active")
    # Four values outside the rational interpolation sample.
    worst = 0.
    for t in (sqrt(2)/4, sqrt(3)/2, 0.87, 0.51):
        coeff, slope = crossing(t, np.zeros(4), np.ones(4))
        ref = np.array([1., t**8])*16/((1-t*t)*(1+t*t)**2)
        worst = max(worst, max(abs(coeff-ref)), max(abs(slope-ref/(2j*(1-t*t)))))
    assert worst < 1e-10
    print("Four off-grid geometries, both residual and secular helicities within 1e-10")

    # Choose the small positive root using q + 1/q, independently of the bracket.
    x = (15672+sqrt(15672**2+4*64*16975))/128
    q = 2/(x+sqrt(x*x-4))
    rng = np.random.default_rng(4711)
    coeff_line = 13.6555216838325
    ratios = np.full(4, q)
    for _ in range(16):
        fields = rng.uniform(.5, 1.5, 4)*np.exp(2j*np.pi*rng.random(4))
        coeff, slope = crossing(.5, ratios, fields)
        expect = coeff_line*np.array([1, q])*fields[0]*fields[1]*(fields[2]*fields[3]).conj()
        assert max(abs(coeff-expect)) < 1e-10
        assert max(abs(slope-expect/1.5j)) < 1e-10
    print("16 complex amplitude quartets, fixed polarization and signed product within 1e-10")

    scores = []
    for _ in range(30):
        ratios = rng.uniform(0, .005, 4)*np.exp(2j*np.pi*rng.random(4))
        coeff, slope = crossing(.5, ratios, np.ones(4))
        assert max(abs(coeff-1.5j*slope)) < 1e-10
        assert abs(coeff[0]*75/1024-1) < .000199
        scores.append(abs(coeff[1]/coeff[0]-q)/max(abs(ratios-q)))
    assert max(scores) < .041
    print("30 complex polarization quartets, largest ratio error factor", f"{max(scores):.8f}")


if __name__ == "__main__":
    run()
