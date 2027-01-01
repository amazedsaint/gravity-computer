"""Independent 84-gate optical adder audit using Galerkin modes and RK4IP.

No SDK or experiment modules are used. Run with --full for all refinements.
"""
import argparse
from collections import Counter
from itertools import product
from math import sqrt

import numpy as np
from scipy.fft import fft, ifft


MILD = (.005, .0001, .02, .03)
STRONG = (.01, .0002, .05, .05)
LIMIT = .064
# (pump amplitude, length) rounded from the design specifications
SECTIONS = ((0., 1.14051899445142), (.291962481300805, 2.11126645471947),
            (4/3, 1.24645048028046))

# One-based gate numbers. 0 is a fresh logical one at each occurrence.
# -1, -2, -3 denote a data pair and the incoming carry for this bit.
NET = ((-1,0), (1,0), (-2,0), (3,0), (2,4), (5,0), (6,0), (2,7), (4,7),
       (8,9), (10,0), (11,0), (-3,0), (13,0), (12,14), (15,0), (16,0),
       (12,17), (14,17), (18,19), (5,15))


def topology(width):
    """Check each physical connection before reusing equal expression trees."""
    used = Counter(wire for row in NET for wire in row)
    used.update((20, 21))  # External sum and carry
    assert used[0] == 12 and all(used[i] == 1 for i in (-1,-2,-3))
    assert len(NET) == 21 and all(1 <= used[i] <= 2 for i in range(1,22))
    assert all(max(src) < i for i,src in enumerate(NET,1))

    # Table rows 0 and 1 are externally supplied fields +T and -T.
    trees, inputs, depths = {}, [(), ()], [0, 0]
    pairs, wires, labels, answers = [], [], [], []
    for a,b in product(range(1 << width), repeat=2):
        trace, truth, sums = [], [], []
        carry_id = 0
        for j in range(width):
            x,y = (a >> j) & 1, (b >> j) & 1
            low = (1 << j) - 1
            c = ((a & low) + (b & low)) >> j
            ids = {-1:x, -2:y, -3:carry_id, 0:1}
            bits = {-1:x, -2:y, -3:c, 0:1}
            for i,(u,v) in enumerate(NET,1):
                key = tuple(sorted((ids[u],ids[v])))
                if key not in trees:
                    trees[key] = len(inputs)
                    inputs.append(key)
                    depths.append(1 + max(depths[k] for k in key))
                ids[i] = trees[key]
                trace.append(ids[i])
                bits[i] = 1 - bits[u]*bits[v]
                truth.append(1 - 2*bits[i])
            assert bits[5] == 1 - (x & y) and bits[10] == x ^ y
            assert bits[15] == 1 - ((x ^ y) & c)
            assert bits[20] == ((a+b) >> j) & 1
            assert bits[21] == (x+y+c)//2
            sums.append(ids[20])
            carry_id = ids[21]
        assert bits[21] == (a+b) >> width
        pairs.append((a,b))
        wires.append(trace)
        labels.append(truth)
        answers.append(sums + [carry_id])
    assert width != 4 or len(trees) == 944
    return inputs, np.array(depths), pairs, np.array(wires), np.array(labels), np.array(answers)


def section(s, pump, length, parameters, half, steps):
    """Advance Fourier coefficients of both envelopes in a moving linear frame."""
    w,d,loss,mu = parameters
    n = s.shape[-1]
    h = length / steps
    index = np.arange(n)
    index[index >= n//2] -= n
    k = index * (np.pi / half)
    phase = np.stack((.5*d*k**2, d*k**2 - w*k - mu))
    halfstep = np.exp((.5*h) * (1j*phase - loss/2))
    # Exact projection of each quadratic product on the retained band.
    cut = np.abs(index) >= n//3
    assert n % 6 == 0
    y = np.stack([s, np.broadcast_to(pump,s.shape)],axis=-2)
    assert np.all(y[...,cut] == 0)

    def rhs(v):
        a,b = ifft(v, axis=-1, norm="forward").swapaxes(0,1)
        term = np.stack((a.conj()*b, -a*a), axis=1)
        result = fft(term, axis=-1, norm="forward")
        result[...,cut] = 0.
        return h * result

    start = np.sum(abs(y)**2,axis=(1,2))
    for _ in range(steps):
        middle = halfstep*y
        k1 = halfstep*rhs(y)
        k2 = rhs(middle + .5*k1)
        k3 = rhs(middle + .5*k2)
        k4 = rhs(halfstep*(middle + k3))
        y = halfstep*(middle + (k1 + 2*k2 + 2*k3)/6) + k4/6
    end = np.sum(abs(y)**2,axis=(1,2))
    drift = np.abs(end/start - np.exp(-loss*length)).max()
    return y[:,0], y[:,1], drift


def control():
    """Plane-wave solution with walk-off, mismatch, dispersion and equal loss."""
    n,half,length = 384, 2., 1.6
    p = 9
    k = np.pi * p/half
    w,d,loss = .035, .003, .12
    mu = 3*d*k*k - 2*w*k
    signal = np.zeros((1,n),complex)
    harmonic = np.zeros(n,complex)
    signal[0,p], harmonic[2*p] = .7, 1.1
    E = np.hypot(.7,1.1)
    t = -2*np.expm1(-.5*loss*length)/loss
    z = np.arcsinh(1.1/.7) - E*t
    unit = np.exp(.5j*d*k*k*length)
    gain = np.exp(-.5*loss*length)
    expected = (gain*unit*E/np.cosh(z), gain*unit**2*E*np.tanh(z))
    errors = []
    for steps in (24,48,96):
        a,b,_ = section(signal,harmonic,length,(w,d,loss,mu),half,steps)
        a[0,p] -= expected[0]
        b[0,2*p] -= expected[1]
        errors.append(np.max(abs(a)+abs(b)))
    assert errors[-1] < 1e-8 and all(v < u/12 for u,v in zip(errors,errors[1:]))
    print("Plane wave, steps 24 48 96, max absolute error sums",
          *(f"{v:.4g}" for v in errors),flush=True)


def simulate(width, parameters, n, half, steps):
    inputs, depths, pairs, wires, labels, answers = topology(width)
    # Common retarded time clock, offset by half a sample for this audit.
    times = ((np.arange(n) + .5)/n*2 - 1)*half
    profile = fft(np.exp(-times**64), norm="forward")
    profile[n//3:2*n//3+1] = 0.
    fields = np.empty((len(inputs),n),complex)
    fields[0],fields[1] = profile,-profile
    worst_drift = 0.
    for depth in range(1,depths.max()+1):
        nodes = np.flatnonzero(depths == depth)
        for start in range(0,len(nodes),4):
            batch = nodes[start:start+4]
            a,b = np.array([inputs[i] for i in batch]).T
            s = -(fields[a] + fields[b] + profile)/sqrt(3)
            for pump,length in SECTIONS:
                s,_,drift = section(s,pump*profile,length,parameters,half,steps)
                worst_drift = max(worst_drift,drift)
            fields[batch] = s/sqrt(2)
    # Each expression must have one consistent target even if reused.
    expected = np.empty(len(inputs),int)
    expected[:2] = [1,-1]
    expected[wires] = labels
    assert np.array_equal(expected[wires],labels)
    for (a,b),out in zip(pairs,answers):
        assert [1-2*(((a+b)>>j)&1) for j in range(width+1)] == list(expected[out])
    assert np.all(np.isfinite(fields))
    power = np.sum(abs(profile)**2)
    defect = (fields - expected[:,None]*profile)
    err = np.sqrt(np.sum(abs(defect)**2,axis=-1)/power)
    sign = np.real(np.sum(profile.conj()*fields,axis=-1))*expected/power
    assert sign.min() > 0
    full,final = err[wires],err[answers]
    return full,final,sign.min(),worst_drift,pairs


def run(name, width, n, steps, half=2):
    par = dict(mild=MILD, strong=STRONG)[name]
    full,final,margin,drift,pairs = simulate(width,par,n,half,steps)
    ok = np.all(full <= LIMIT,axis=1)
    out = np.all(final <= LIMIT,axis=1)
    print(name,width,n,half,steps,len(pairs),sum(ok),sum(out),f"{full.max():.10f}",
          f"{final.max():.10f}",f"{margin:.10f}",f"{drift:.3g}",flush=True)
    if name == "mild":
        assert ok.all() and out.all()
    if name == "strong":
        assert not ok.any() and not out.any()
    assert drift < 2e-6
    return full


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    control()
    topology(4)
    print("Case bits samples half-window steps pairs all-pass final-pass worst-wire worst-final min-projection power-defect")
    run("mild",1,768,16)
    run("strong",1,1536,24)
    if args.full:
        a = run("mild",4,768,16)
        b = run("mild",4,1536,16)
        c = run("mild",4,1536,32)
        d = run("mild",4,1536,16,4)
        print("Max absolute change in any wire score on doubling steps, bandwidth, window",
              *(f"{np.max(abs(x-y)):.5g}" for x,y in ((b,c),(a,b),(a,d))),flush=True)
