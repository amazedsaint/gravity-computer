"""Convergence of waveform errors in the ideal four-bit ripple adder.

The ideal, memoryless case admits a common waveform parameter q=log(|t|^m)
for every order m. Check that quadrature against a separate direct-time path.
Run from the checkout with python3 experiments/parametric/edges.py.
"""
from math import gamma, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from pulses import exact_signal, three_stages
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.parametric import THREE, route_adder

LIMIT = .064


def topology():
    """Cache identical expression trees, never quantized or rescaled waveforms."""
    paths = {}
    truth = [1, -1]  # Port numbers 0 and 1 refer to supplied +T and -T.
    traces, outputs = [], []

    def bits(word):
        return [(word >> i) & 1 for i in range(4)]

    for left in range(16):
        for right in range(16):
            trace = []

            def gate(a,b):
                pair = tuple(sorted((a,b)))
                if pair not in paths:
                    paths[pair] = len(truth)
                    truth.append(1 if truth[a] == truth[b] == -1 else -1)
                signal = paths[pair]
                trace.append(signal)
                # The balanced splitter sends identical fields to distinct ports.
                return signal, signal

            result = route_adder(bits(left), bits(right), gate, 0, 1)
            assert result.gates == len(trace) == 84
            assert len(result.fields) == 5
            assert all(truth[p] == 1 - 2*(((left+right) >> k) & 1)
                       for k,p in enumerate(result.fields))
            traces.append(trace)
            outputs.append(result.fields)
    return tuple(paths), np.array(truth), np.array(traces), np.array(outputs)


PATHS, SIGNS, WIRES, OUTPUTS = topology()


def rational_stage(s, b, length):
    """Independent real transfer in the variable u=s exp(E L)/(E+b)."""
    E = np.hypot(s,b)
    u = np.divide(s, E+b, out=np.zeros_like(s), where=E+b>0)*np.exp(E*length)
    return 2*E*u/(1+u*u)


def defects(profile, direct=False):
    """Propagate the unmodified signal through every gate before scoring it."""
    stages = three_stages() if direct else [
        (stage.pump,stage.length,stage.transmission) for stage in THREE]
    transfer = exact_signal if direct else rational_stage
    settings = [(pump*profile, length, scale) for pump,length,scale in stages]
    fields = np.empty((len(PATHS)+2, len(profile)))
    fields[0], fields[1] = profile, -profile
    for index, (a,b) in enumerate(PATHS, 2):
        s = -(fields[a]+fields[b]+profile)/sqrt(3)
        for pump,length,scale in settings:
            s = transfer(s,pump,length)*scale
        fields[index] = s if direct else s/sqrt(2)
    assert np.isfinite(fields).all()
    # Multiply by the desired sign only after the last gate. Subtract T so
    # the tail of the log-coordinate integrand vanishes on the flat plateau.
    fields *= SIGNS[:,None]
    fields -= profile
    return fields


def errors(delta, weights):
    return np.sqrt(np.einsum("ij,ij,j->i",delta,delta,weights))


def score(delta, profile, weights):
    err = errors(delta,weights)
    projection = 1+np.einsum("ij,j->i",delta,profile*weights)
    return err, float(projection.min())


def summarize(tag, order, sample_count, stats):
    err, margin = stats
    all_wires = err[WIRES].max(axis=1)
    final = err[OUTPUTS].max(axis=1)
    passed = np.count_nonzero(all_wires <= LIMIT)
    passed_final = np.count_nonzero(final <= LIMIT)
    print(f"{tag:12s} {order:3d} {sample_count:6d} {passed:3d} {passed_final:3d}"
          f" {all_wires.max():.11f} {final.max():.11f} {margin:.10f}")
    assert margin > 0
    return passed, passed_final


def direct_time(m, t, w):
    p = np.exp(-t**m)
    return score(defects(p,direct=True), p, w/np.sum(w*p*p))


def uniform(m, n, half_step=False):
    # Even waveforms on [-2,2). Only one half needs propagation.
    h = 4/n
    if half_step:
        t = (np.arange(n//2)+.5)*h
        w = np.ones_like(t)
    else:
        t = np.arange(n//2+1)*h
        w = np.ones_like(t)
        w[[0,-1]] = .5
    return direct_time(m, t, w)


def gauss(m, k):
    # Fixed, nonuniform panels in the original time coordinate.
    ends = np.r_[0.,.5,.75,np.linspace(.875,1.125,33),1.25,1.5,2.]
    x,w = roots_legendre(k)
    half = np.diff(ends)[:,None]/2
    t = (ends[:-1,None]+half*(1+x)).ravel()
    stats = direct_time(m, t, (w*half).ravel())
    return len(t),stats


class LogGrid:
    def __init__(self, n, low=-30., high=4.):
        self.h = (high-low)/n
        self.q = low + (np.arange(n)+.5)*self.h
        self.p = np.exp(-np.exp(self.q))
        self.delta = defects(self.p)

    def weights(self, m):
        half_norm_sq = gamma(1+1/m)*2**(-1/m)
        return self.h*np.exp(self.q/m)/(m*half_norm_sq)

    def evaluate(self,m):
        return score(self.delta,self.p,self.weights(m))

    def crossing(self):
        def residual(m):
            return errors(self.delta,self.weights(m)).max()-LIMIT
        return brentq(residual,66.,67.,xtol=1.e-10)


def main():
    print("Ideal three-stage gate. Four-bit ripple adder, 256 ordered pairs, 84 gates, five final fields.")
    print("Distinct symmetric gate evaluations across the 256 rows",len(PATHS))
    print("Rule, m, nodes, all-pass, final-pass, max wire error, max final error, min signed projection")
    for n in (1024,2048,4096,8192,16384):
        stats = uniform(64,n)
        summarize("uniform",64,n,stats)
        if n <= 2048:
            summarize("midpoint",64,n,uniform(64,n,True))
    direct64 = stats
    orders = (64,66,67,96,128)
    reference = LogGrid(4096)
    tests = {m:reference.evaluate(m) for m in orders}
    for m in orders:
        for k in (32,96):
            n,stats = gauss(m,k)
            summarize("time Gauss",m,n,stats)
        diff = np.max(abs(stats[0]-tests[m][0]))
        print(f"Max difference from 4096 log nodes over individual errors at m={m} {diff:.3g}")
        assert diff<1.e-9
        assert abs(stats[1]-tests[m][1])<1.e-8
    assert np.max(abs(direct64[0]-tests[64][0]))<1.e-7
    for n in (512,1024,2048,4096,8192):
        grid = reference if n == 4096 else LogGrid(n)
        for m in orders:
            stats = grid.evaluate(m)
            count = summarize("log midpoint",m,n,stats)
            if n>=2048:
                assert np.max(abs(stats[0]-tests[m][0]))<1.e-8
                assert count == (248 if m<=66 else 256,256)
        if n>=2048:
            print(f"Estimated order at equality, local bracket [66,67], {n} points {grid.crossing():.9f}")
    del grid
    extended = LogGrid(4096,-40.,5.)
    drift = max(np.max(abs(extended.evaluate(m)[0]-tests[m][0])) for m in orders)
    print(f"Max wire error change extending log window [-30,4] to [-40,5] {drift:.3g}")
    assert drift < 1.e-8
    err, _ = tests[64]
    pairs, gates = np.nonzero(err[WIRES]>LIMIT)
    assert np.all(gates==77)
    assert [divmod(int(j),16) for j in pairs] == [(x,16-x) for x in range(1,16,2)]
    print("Order 64 failed inputs",[(int(j)//16,int(j)%16) for j in pairs])
    print("Only failing gate (one-based)",int(gates[0])+1)
    print(f"Largest passing error {err[err<=LIMIT].max():.11f}")
    idx = err.argmax()
    col = abs(reference.delta[idx]).argmax()
    peak = abs(reference.delta[idx,col])
    print(f"Worst wire near |t|={np.exp(reference.q[col]/64):.7f}, "
          f"target={reference.p[col]:.6f}, signed field={reference.delta[idx,col]+reference.p[col]:.6f}, "
          f"absolute error={peak:.6f}")
    assert peak > .7 and reference.delta[idx,col]+reference.p[col] < 0
    assert np.all(WIRES[pairs,77] == idx)
    # Integrate the squared defect inside 0.99 to 1.01 directly in time.
    x,w = roots_legendre(96)
    t = (np.arange(8)[:,None]+(1+x)/2)*.0025+.99
    p = np.exp(-t.ravel()**64)
    partial = defects(p,direct=True)[idx]**2
    edge = np.sum(partial.reshape(8,-1)*w)*.00125
    fraction = edge/(err[idx]**2 * gamma(1+1/64)*2**(-1/64))
    print(f"Worst-wire fraction of squared error where 0.99 < |t| < 1.01: {fraction:.8f}")
    assert .94 < fraction < .96
    c = np.sum(reference.delta**2,axis=1)*reference.h
    print(f"Estimated maximum square-root coefficient of the large-order error {np.sqrt(c.max()):.9f}")
    for m in orders:
        bandwidth = sqrt(m*2**(2/m-2)*gamma(2-1/m)/gamma(1+1/m))
        print(f"Order {m} input RMS angular bandwidth {bandwidth:.8f}")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
